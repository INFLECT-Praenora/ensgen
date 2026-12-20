// C API boundary (spec section 10). Every entry point catches C++ exceptions and turns them into status codes.
#include "ensgen.h"

#include "config.hpp"
#include "data.hpp"
#include "ensemble.hpp"
#include "export.hpp"
#include "library.hpp"
#include "model.hpp"
#include "version.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <exception>
#include <limits>
#include <memory>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

using ensgen::Config;
using ensgen::KeyType;
using ensgen::Status;
using ensgen::Value;

struct ens_handle {
    std::mutex mutex;  // serializes every call on this handle
    int state = ENS_CONFIGURING;
    Config config;
    std::vector<ensgen::Compartment> compartments;
    ensgen::ProcessLibrary library;
    ensgen::DataStore data;
    std::vector<ensgen::Model> seeds;  // seed models (init.mode = seed), on the handle's compartments
    std::vector<const char*> request_species;  // pointers into data.species(), for ens_get_data_request
    // Created by the first push. Shared so that ens_wait and ens_stop can wait without holding `mutex`.
    std::shared_ptr<ensgen::Ensemble> ensemble;
    bool started = false;  // workers started (with debug.push_at_generation, once every listed push is in)

    std::mutex error_mutex;
    std::unordered_map<std::thread::id, std::string> errors;  // last error per calling thread

    void set_error(const std::string& msg) {
        std::lock_guard<std::mutex> lock(error_mutex);
        errors[std::this_thread::get_id()] = msg;
    }
    const char* error() {
        std::lock_guard<std::mutex> lock(error_mutex);
        return errors[std::this_thread::get_id()].c_str();  // node-based map: pointer stays valid
    }
};

namespace {

// Error for calls made with a NULL handle, read back by ens_last_error(NULL).
thread_local std::string g_null_handle_error;

int fail(ens_handle* h, int code, const std::string& msg) {
    if (h)
        h->set_error(msg);
    else
        g_null_handle_error = msg;
    return code;
}

int report(ens_handle* h, const Status& s) { return s.ok() ? ENS_OK : fail(h, s.code, s.message); }

// Runs `body` with the handle locked; maps exceptions to status codes. An internal error stops the handle.
template <class F>
int guarded(ens_handle* h, const char* fn, F&& body) {
    if (!h) return fail(nullptr, ENS_ERR_ARG, std::string(fn) + ": handle is NULL");
    try {
        std::lock_guard<std::mutex> lock(h->mutex);
        return body();
    } catch (const std::bad_alloc&) {
        return fail(h, ENS_ERR_NOMEM, std::string(fn) + ": out of memory");
    } catch (const std::exception& e) {
        h->state = ENS_STOPPED;
        return fail(h, ENS_ERR_INTERNAL, std::string(fn) + ": internal error: " + e.what());
    } catch (...) {
        h->state = ENS_STOPPED;
        return fail(h, ENS_ERR_INTERNAL, std::string(fn) + ": internal error");
    }
}

int need_key(ens_handle* h, const char* fn, const char* key) {
    if (!key) return fail(h, ENS_ERR_ARG, std::string(fn) + ": key is NULL");
    return ENS_OK;
}

int need_configuring(ens_handle* h, const char* fn) {
    if (h->state != ENS_CONFIGURING)
        return fail(h, ENS_ERR_STATE, std::string(fn) + ": configuration can only change before the run starts");
    return ENS_OK;
}

int set_value(ens_handle* h, const char* fn, const char* key, const Value& v) {
    return guarded(h, fn, [&]() -> int {
        if (int rc = need_key(h, fn, key)) return rc;
        if (int rc = need_configuring(h, fn)) return rc;
        return report(h, h->config.set(key, v));
    });
}

template <class T>
int get_value(ens_handle* h, const char* fn, const char* key, KeyType type, T* out) {
    return guarded(h, fn, [&]() -> int {
        if (int rc = need_key(h, fn, key)) return rc;
        if (!out) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        Value v;
        Status s = h->config.get(key, type, v);
        if (!s.ok()) return report(h, s);
        *out = std::get<T>(v);
        return ENS_OK;
    });
}

char* copy_string(const std::string& s) {
    char* p = static_cast<char*>(std::malloc(s.size() + 1));
    if (!p) throw std::bad_alloc();
    std::memcpy(p, s.c_str(), s.size() + 1);
    return p;
}

}  // namespace

extern "C" {

const char* ens_version(void) { return ensgen::kVersion; }

ens_handle* ens_create(void) {
    try {
        return new ens_handle();
    } catch (...) {
        g_null_handle_error = "ens_create: out of memory";
        return nullptr;
    }
}

void ens_destroy(ens_handle* h) {
    if (!h) return;
    try {
        if (h->ensemble) h->ensemble->stop();
    } catch (...) {
    }
    delete h;
}

const char* ens_last_error(ens_handle* h) {
    if (!h) return g_null_handle_error.c_str();
    try {
        return h->error();
    } catch (...) {
        return "ens_last_error: out of memory";
    }
}

void ens_free(void* p) { std::free(p); }

int ens_set_int(ens_handle* h, const char* key, int64_t v) { return set_value(h, "ens_set_int", key, v); }

int ens_set_double(ens_handle* h, const char* key, double v) { return set_value(h, "ens_set_double", key, v); }

int ens_set_bool(ens_handle* h, const char* key, int v) { return set_value(h, "ens_set_bool", key, v != 0); }

int ens_set_string(ens_handle* h, const char* key, const char* v) {
    const char* fn = "ens_set_string";
    return guarded(h, fn, [&]() -> int {
        if (int rc = need_key(h, fn, key)) return rc;
        if (!v) return fail(h, ENS_ERR_ARG, std::string(fn) + ": value is NULL");
        if (int rc = need_configuring(h, fn)) return rc;
        // Int-list keys (debug.push_at_generation) are set from their text form, e.g. "10,20".
        const ensgen::KeyDef* d = ensgen::find_key(key);
        if (d && d->type == KeyType::IntList) return report(h, h->config.set_from_text(key, v));
        return report(h, h->config.set(key, std::string(v)));
    });
}

int ens_get_int(ens_handle* h, const char* key, int64_t* out) {
    return get_value(h, "ens_get_int", key, KeyType::Int, out);
}

int ens_get_double(ens_handle* h, const char* key, double* out) {
    return get_value(h, "ens_get_double", key, KeyType::Double, out);
}

int ens_get_bool(ens_handle* h, const char* key, int* out) {
    const char* fn = "ens_get_bool";
    return guarded(h, fn, [&]() -> int {
        if (int rc = need_key(h, fn, key)) return rc;
        if (!out) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        Value v;
        Status s = h->config.get(key, KeyType::Bool, v);
        if (!s.ok()) return report(h, s);
        *out = std::get<bool>(v) ? 1 : 0;
        return ENS_OK;
    });
}

int ens_get_string(ens_handle* h, const char* key, char** out) {
    const char* fn = "ens_get_string";
    return guarded(h, fn, [&]() -> int {
        if (int rc = need_key(h, fn, key)) return rc;
        if (!out) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        Value v;
        Status s = h->config.get(key, KeyType::String, v);
        if (!s.ok()) return report(h, s);
        *out = copy_string(std::get<std::string>(v));
        return ENS_OK;
    });
}

int ens_load_config(ens_handle* h, const char* path) {
    const char* fn = "ens_load_config";
    return guarded(h, fn, [&]() -> int {
        if (!path) return fail(h, ENS_ERR_ARG, std::string(fn) + ": path is NULL");
        if (int rc = need_configuring(h, fn)) return rc;
        return report(h, h->config.load_file(path));
    });
}

int ens_add_compartment(ens_handle* h, const char* name, double volume) {
    const char* fn = "ens_add_compartment";
    return guarded(h, fn, [&]() -> int {
        if (!name) return fail(h, ENS_ERR_ARG, std::string(fn) + ": name is NULL");
        if (int rc = need_configuring(h, fn)) return rc;
        std::string n = name;
        bool ident = !n.empty() && (std::isalpha(static_cast<unsigned char>(n[0])) || n[0] == '_');
        for (char c : n) ident = ident && (std::isalnum(static_cast<unsigned char>(c)) || c == '_');
        if (!ident) return fail(h, ENS_ERR_ARG, std::string(fn) + ": '" + n + "' is not a valid compartment name");
        if (!(volume > 0) || !std::isfinite(volume))
            return fail(h, ENS_ERR_ARG, std::string(fn) + ": volume of '" + n + "' must be positive and finite");
        for (const auto& c : h->compartments)
            if (c.name == n) return fail(h, ENS_ERR_ARG, std::string(fn) + ": compartment '" + n + "' already exists");
        h->compartments.push_back({n, volume});
        return ENS_OK;
    });
}

int ens_set_observed_species(ens_handle* h, int n, const char** ids) {
    const char* fn = "ens_set_observed_species";
    return guarded(h, fn, [&]() -> int {
        if (n < 1 || !ids) return fail(h, ENS_ERR_ARG, std::string(fn) + ": need n >= 1 species ids");
        if (int rc = need_configuring(h, fn)) return rc;
        std::vector<std::string> v;
        for (int i = 0; i < n; ++i) {
            if (!ids[i]) return fail(h, ENS_ERR_ARG, std::string(fn) + ": id " + std::to_string(i) + " is NULL");
            v.emplace_back(ids[i]);
        }
        ensgen::Status st = h->data.set_species(v);
        if (!st.ok()) return fail(h, st.code, std::string(fn) + ": " + st.message);
        h->request_species.clear();
        for (const auto& s2 : h->data.species()) h->request_species.push_back(s2.c_str());
        return ENS_OK;
    });
}

int ens_load_process_library(ens_handle* h, const char* path) {
    const char* fn = "ens_load_process_library";
    return guarded(h, fn, [&]() -> int {
        if (!path) return fail(h, ENS_ERR_ARG, std::string(fn) + ": path is NULL");
        if (int rc = need_configuring(h, fn)) return rc;
        return report(h, h->library.load_file(path));
    });
}

int ens_load_process_library_string(ens_handle* h, const char* text) {
    const char* fn = "ens_load_process_library_string";
    return guarded(h, fn, [&]() -> int {
        if (!text) return fail(h, ENS_ERR_ARG, std::string(fn) + ": text is NULL");
        if (int rc = need_configuring(h, fn)) return rc;
        return report(h, h->library.load_text(text, "<string>"));
    });
}

int ens_add_seed_model(ens_handle* h, const char* text) {
    const char* fn = "ens_add_seed_model";
    return guarded(h, fn, [&]() -> int {
        if (!text) return fail(h, ENS_ERR_ARG, std::string(fn) + ": text is NULL");
        if (int rc = need_configuring(h, fn)) return rc;
        if (h->compartments.empty())
            return fail(h, ENS_ERR_STATE, std::string(fn) + ": add the compartments before seed models");
        ensgen::Model m;
        ensgen::Status st = ensgen::import_antimony(text, "<seed>", m);
        if (!st.ok()) return fail(h, st.code, std::string(fn) + ": " + st.message);
        try {
            m.set_compartments(std::make_shared<const std::vector<ensgen::Compartment>>(h->compartments));
        } catch (const std::invalid_argument& e) {
            return fail(h, ENS_ERR_ARG, std::string(fn) + ": " + e.what());
        }
        h->seeds.push_back(std::move(m));
        return ENS_OK;
    });
}

int ens_get_data_request(ens_handle* h, ens_data_request* out) {
    const char* fn = "ens_get_data_request";
    return guarded(h, fn, [&]() -> int {
        if (!out) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        // v1 echoes the configuration (spec section 8).
        Value v;
        ens_data_request r{};
        r.n_species = static_cast<int>(h->request_species.size());
        r.species = h->request_species.empty() ? nullptr : h->request_species.data();
        h->config.get("data.t_start", KeyType::Double, v);
        r.t_start = std::get<double>(v);
        h->config.get("data.t_end", KeyType::Double, v);
        r.t_end = std::get<double>(v);
        h->config.get("data.n_points", KeyType::Int, v);
        r.n_points = static_cast<int>(std::get<int64_t>(v));
        *out = r;
        return ENS_OK;
    });
}

int ens_push_data(ens_handle* h, const ens_timeseries* ts) {
    const char* fn = "ens_push_data";
    return guarded(h, fn, [&]() -> int {
        if (!ts) return fail(h, ENS_ERR_ARG, std::string(fn) + ": timeseries is NULL");
        if (h->state == ENS_STOPPED) return fail(h, ENS_ERR_STATE, std::string(fn) + ": the handle has stopped");
        if (ts->n_species < 1 || ts->n_points < 1)
            return fail(h, ENS_ERR_ARG, std::string(fn) + ": n_species and n_points must be at least 1");
        if (!ts->species || !ts->times || !ts->values)
            return fail(h, ENS_ERR_ARG, std::string(fn) + ": species, times and values are required");
        const size_t ns = static_cast<size_t>(ts->n_species), np = static_cast<size_t>(ts->n_points);
        ensgen::Push p;
        for (size_t i = 0; i < ns; ++i) {
            if (!ts->species[i]) return fail(h, ENS_ERR_ARG, std::string(fn) + ": species name " + std::to_string(i) + " is NULL");
            p.species.emplace_back(ts->species[i]);
        }
        p.times.assign(ts->times, ts->times + np);
        p.values.assign(ts->values, ts->values + np * ns);
        if (ts->sigma) p.sigma.assign(ts->sigma, ts->sigma + np * ns);
        if (ts->missing) p.missing.assign(ts->missing, ts->missing + np * ns);
        if (h->state == ENS_CONFIGURING) {
            // The first push starts the run (CONFIGURING -> RUNNING). Checked on a copy of the data store, so a
            // configuration error leaves the handle as it was and the host can fix it and push again.
            ensgen::DataStore data = h->data;
            ensgen::Status st = data.push(p);
            if (!st.ok()) return fail(h, st.code, std::string(fn) + ": " + st.message);
            ensgen::EnsembleInputs in;
            in.config = h->config;
            in.compartments = std::make_shared<const std::vector<ensgen::Compartment>>(h->compartments);
            in.library = std::make_shared<const ensgen::ProcessLibrary>(h->library);
            in.observed = data.species();
            in.seeds = h->seeds;
            in.data = data.current();
            std::shared_ptr<ensgen::Ensemble> e;
            try {
                e = std::make_shared<ensgen::Ensemble>(std::move(in));
            } catch (const std::invalid_argument& ex) {
                return fail(h, ENS_ERR_ARG, std::string(fn) + ": cannot start: " + ex.what());
            }
            h->data = std::move(data);
            h->ensemble = e;
            h->state = ENS_RUNNING;
        } else {
            // A later push: a new data version; running runs switch to it and converged members are re-scored.
            ensgen::Status st = h->data.push(p);
            if (!st.ok()) return fail(h, st.code, std::string(fn) + ": " + st.message);
            h->ensemble->push(h->data.current());
            h->state = ENS_RUNNING;
        }
        // With debug.push_at_generation (n counts) the runs start once all n + 1 pushes are in, so when each push
        // takes effect doesn't depend on when the host made it (spec section 11).
        if (!h->started && h->ensemble->versions() >= h->ensemble->debug_pushes().size() + 1) {
            h->started = true;
            h->ensemble->start();
        }
        return ENS_OK;
    });
}

}  // extern "C"

// Helpers for the functions below; outside extern "C" because some return C++ types.
namespace {

// The handle's state follows the ensemble's (the scheduler moves it to COMPLETE or STOPPED).
void sync_state(ens_handle* h) {
    if (!h->ensemble || h->state == ENS_STOPPED) return;
    switch (h->ensemble->status().state) {
        case ensgen::EnsembleState::Running: h->state = ENS_RUNNING; break;
        case ensgen::EnsembleState::Complete: h->state = ENS_COMPLETE; break;
        case ensgen::EnsembleState::Stopped: h->state = ENS_STOPPED; break;
    }
}

// The members snapshot, or an error if there is no ensemble yet.
int member(ens_handle* h, const char* fn, int i, ensgen::Member& out) {
    if (!h->ensemble) return fail(h, ENS_ERR_STATE, std::string(fn) + ": no data has been pushed yet");
    std::vector<ensgen::Member> ms = h->ensemble->members();
    if (i < 0 || static_cast<size_t>(i) >= ms.size())
        return fail(h, ENS_ERR_ARG, std::string(fn) + ": member " + std::to_string(i) + " out of range (" +
                                        std::to_string(ms.size()) + " members)");
    out = std::move(ms[static_cast<size_t>(i)]);
    return ENS_OK;
}

std::string fmt17(double v) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

}  // namespace

extern "C" {

int ens_get_status(ens_handle* h, ens_status* out) {
    const char* fn = "ens_get_status";
    return guarded(h, fn, [&]() -> int {
        if (!out) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        sync_state(h);
        ens_status s{};
        s.state = h->state;
        s.data_version = h->data.version();
        if (h->ensemble) {
            ensgen::EnsembleStatus e = h->ensemble->status();
            s.n_target = e.n_target;
            s.n_converged = e.n_converged;
            s.n_evolving = e.n_evolving;
            s.n_resuming = e.n_resuming;
            s.n_failed_runs = e.n_failed_runs;
            s.best_fitness = e.best_fitness;
            s.worst_member_fitness = e.worst_member_fitness;
        } else {
            Value v;
            if (h->config.get("ensemble.size", KeyType::Int, v).ok()) s.n_target = static_cast<int>(std::get<int64_t>(v));
            s.best_fitness = s.worst_member_fitness = std::numeric_limits<double>::infinity();
        }
        *out = s;
        return ENS_OK;
    });
}

int ens_wait(ens_handle* h, int timeout_ms) {
    const char* fn = "ens_wait";
    std::shared_ptr<ensgen::Ensemble> e;
    int rc = guarded(h, fn, [&]() -> int {
        if (!h->ensemble) return fail(h, ENS_ERR_STATE, std::string(fn) + ": no data has been pushed yet");
        e = h->ensemble;
        return ENS_OK;
    });
    if (rc != ENS_OK) return rc;
    bool done = false;
    try {
        done = e->wait(timeout_ms);  // without the handle lock: status calls keep working meanwhile
    } catch (const std::exception& ex) {
        return guarded(h, fn, [&]() -> int { return fail(h, ENS_ERR_INTERNAL, std::string(fn) + ": " + ex.what()); });
    }
    if (!done) return ENS_TIMEOUT;
    return guarded(h, fn, [&]() -> int {
        sync_state(h);
        if (h->state == ENS_COMPLETE) return ENS_OK;
        std::string why = e->status().error;
        return fail(h, ENS_ERR_STATE, std::string(fn) + ": the handle has stopped" + (why.empty() ? "" : ": " + why));
    });
}

int ens_stop(ens_handle* h) {
    std::shared_ptr<ensgen::Ensemble> e;
    int rc = guarded(h, "ens_stop", [&]() -> int {
        h->state = ENS_STOPPED;
        e = h->ensemble;
        return ENS_OK;
    });
    if (rc != ENS_OK || !e) return rc;
    try {
        e->stop();  // waits for the workers, without the handle lock
    } catch (...) {
        return guarded(h, "ens_stop", [&]() -> int { return fail(h, ENS_ERR_INTERNAL, "ens_stop: internal error"); });
    }
    return ENS_OK;
}

int ens_get_member_count(ens_handle* h, int* n) {
    const char* fn = "ens_get_member_count";
    return guarded(h, fn, [&]() -> int {
        if (!n) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        *n = h->ensemble ? static_cast<int>(h->ensemble->members().size()) : 0;
        return ENS_OK;
    });
}

int ens_get_member_fitness(ens_handle* h, int i, double* f) {
    const char* fn = "ens_get_member_fitness";
    return guarded(h, fn, [&]() -> int {
        if (!f) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        ensgen::Member m;
        if (int rc = member(h, fn, i, m)) return rc;
        *f = m.fitness;
        return ENS_OK;
    });
}

int ens_export_member_antimony(ens_handle* h, int i, char** text) {
    const char* fn = "ens_export_member_antimony";
    return guarded(h, fn, [&]() -> int {
        if (!text) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        ensgen::Member m;
        if (int rc = member(h, fn, i, m)) return rc;
        ensgen::ExportInfo info;
        Value v;
        h->config.get("rng.seed", KeyType::Int, v);
        info.seed = std::to_string(std::get<int64_t>(v));
        info.slot = std::to_string(m.slot);
        info.attempt = std::to_string(m.attempt);
        info.data_version = std::to_string(m.data->data->version);
        info.fitness = fmt17(m.fitness);
        info.start_time = fmt17(m.data->t0);
        *text = copy_string(ensgen::export_antimony(m.model, info));
        return ENS_OK;
    });
}

int ens_get_member_parameters(ens_handle* h, int i, int* n, char*** names, double** values) {
    const char* fn = "ens_get_member_parameters";
    return guarded(h, fn, [&]() -> int {
        if (!n || !names || !values) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        *n = 0;
        *names = nullptr;
        *values = nullptr;
        ensgen::Member m;
        if (int rc = member(h, fn, i, m)) return rc;
        const size_t count = m.model.params.size();
        if (count == 0) return ENS_OK;
        // One block for the names: the pointer array, then the strings it points to, so one ens_free releases it.
        size_t bytes = count * sizeof(char*);
        for (const auto& p : m.model.params) bytes += p.name.size() + 1;
        char** block = static_cast<char**>(std::malloc(bytes));
        if (!block) throw std::bad_alloc();
        double* vals = static_cast<double*>(std::malloc(count * sizeof(double)));
        if (!vals) {
            std::free(block);
            throw std::bad_alloc();
        }
        char* text = reinterpret_cast<char*>(block + count);
        for (size_t k = 0; k < count; ++k) {
            const std::string& name = m.model.params[k].name;
            std::memcpy(text, name.c_str(), name.size() + 1);
            block[k] = text;
            text += name.size() + 1;
            vals[k] = m.model.param_values[k];
        }
        *n = static_cast<int>(count);
        *names = block;
        *values = vals;
        return ENS_OK;
    });
}

int ens_simulate_member(ens_handle* h, int i, int n_times, const double* times, int n_species, const char** species,
                        double* out) {
    const char* fn = "ens_simulate_member";
    return guarded(h, fn, [&]() -> int {
        if (n_times < 1 || !times) return fail(h, ENS_ERR_ARG, std::string(fn) + ": need n_times >= 1 times");
        if (n_species < 1 || !species) return fail(h, ENS_ERR_ARG, std::string(fn) + ": need n_species >= 1 species");
        if (!out) return fail(h, ENS_ERR_ARG, std::string(fn) + ": output pointer is NULL");
        ensgen::Member m;
        if (int rc = member(h, fn, i, m)) return rc;
        std::vector<int> idx;
        for (int k = 0; k < n_species; ++k) {
            if (!species[k]) return fail(h, ENS_ERR_ARG, std::string(fn) + ": species " + std::to_string(k) + " is NULL");
            const int j = m.model.find_species(species[k]);
            if (j < 0)
                return fail(h, ENS_ERR_ARG, std::string(fn) + ": member " + std::to_string(i) + " has no species '" +
                                                species[k] + "'");
            idx.push_back(j);
        }
        // Starts where fitness starts, at the first data time, from the member's initial values.
        const double t0 = m.data->t0;
        std::vector<double> ts(times, times + n_times);
        for (size_t k = 0; k < ts.size(); ++k)
            if (!(ts[k] >= t0) || (k > 0 && !(ts[k] > ts[k - 1])))
                return fail(h, ENS_ERR_ARG, std::string(fn) + ": times must increase and start at or after t = " +
                                                fmt17(t0) + " (the first data time)");
        std::vector<double> y0;
        for (const auto& sp : m.model.species) y0.push_back(sp.initial);
        std::vector<double> traj;
        ensgen::Integrator integ;
        const ensgen::SimResult r = integ.simulate(m.model, y0, t0, ts, traj, h->ensemble->run_settings().fitness.sim);
        if (!r.ok())
            return fail(h, ENS_ERR_ARG, std::string(fn) + ": simulation failed (" + ensgen::sim_status_name(r.status) +
                                            " at t = " + fmt17(r.t_fail) + ")");
        const size_t ns = m.model.species.size();
        for (size_t t = 0; t < ts.size(); ++t)
            for (size_t k = 0; k < idx.size(); ++k)
                out[t * idx.size() + k] = traj[t * ns + static_cast<size_t>(idx[k])];
        return ENS_OK;
    });
}

}  // extern "C"
