// Ensemble manager through the C API (spec sections 8, 10 and 11; milestone M7).
#include "doctest.h"
#include "ensgen.h"

#include "data.hpp"
#include "engine.hpp"
#include "ensemble.hpp"
#include "export.hpp"

#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

// The template section of plbuild's pool (as test_run.cpp uses).
std::string templates_text() {
    std::string text = read_file(std::string(ENSGEN_TEST_DATADIR) + "/bianconi2012_pool.ant");
    text = text.substr(0, text.find("// Curated processes ("));
    return text.substr(0, text.rfind("// ==="));
}

std::string r1_text() { return read_file(std::string(ENSGEN_TEST_DATADIR) + "/models/r1_chain.ant"); }

// R1 with its two rate constants moved away from the truth: a seed that converges in a few dozen generations.
std::string r1_seed_text() {
    std::string s = r1_text();
    s.replace(s.find("J1_k = 0.5"), 10, "J1_k = 2");
    s.replace(s.find("J2_k = 0.2"), 10, "J2_k = 0.04");
    return s;
}

struct Series {
    std::vector<std::string> species{"A_cell", "B_cell", "C_cell"};
    std::vector<double> times, values;
};

Series r1_series() {
    Model truth;
    REQUIRE(import_antimony(r1_text(), "r1", truth).ok());
    Series s;
    std::vector<double> y0;
    for (int k = 0; k <= 20; ++k) s.times.push_back(k);
    for (const auto& sp : truth.species) y0.push_back(sp.initial);
    Integrator integ;
    SimOptions o;
    o.rtol = 1e-10;
    o.atol = 1e-12;
    REQUIRE(integ.simulate(truth, y0, 0, s.times, s.values, o).ok());
    return s;
}

// A configured handle (not yet started). `threads` workers, `size` members.
ens_handle* r1_handle(int threads, int size) {
    ens_handle* h = ens_create();
    REQUIRE(h);
    REQUIRE(ens_add_compartment(h, "cell", 1.0) == ENS_OK);
    const char* obs[] = {"A_cell", "B_cell", "C_cell"};
    REQUIRE(ens_set_observed_species(h, 3, obs) == ENS_OK);
    REQUIRE(ens_load_process_library_string(h, templates_text().c_str()) == ENS_OK);
    REQUIRE(ens_set_string(h, "init.mode", "seed") == ENS_OK);
    REQUIRE(ens_add_seed_model(h, r1_seed_text().c_str()) == ENS_OK);
    REQUIRE(ens_set_int(h, "population.size", 20) == ENS_OK);
    REQUIRE(ens_set_int(h, "run.max_generations", 300) == ENS_OK);
    REQUIRE(ens_set_int(h, "ensemble.size", size) == ENS_OK);
    REQUIRE(ens_set_int(h, "threads", threads) == ENS_OK);
    REQUIRE(ens_set_int(h, "rng.seed", 7) == ENS_OK);
    return h;
}

int push(ens_handle* h, const Series& s) {
    std::vector<const char*> names;
    for (const auto& n : s.species) names.push_back(n.c_str());
    ens_timeseries ts{};
    ts.n_species = static_cast<int>(names.size());
    ts.species = names.data();
    ts.n_points = static_cast<int>(s.times.size());
    ts.times = s.times.data();
    ts.values = s.values.data();
    return ens_push_data(h, &ts);
}

std::vector<std::string> exports(ens_handle* h) {
    int n = 0;
    REQUIRE(ens_get_member_count(h, &n) == ENS_OK);
    std::vector<std::string> out;
    for (int i = 0; i < n; ++i) {
        char* text = nullptr;
        REQUIRE(ens_export_member_antimony(h, i, &text) == ENS_OK);
        out.emplace_back(text);
        ens_free(text);
    }
    return out;
}

}  // namespace

TEST_CASE("an ensemble produces ensemble.size members, each below fitness.threshold") {
    const Series s = r1_series();
    ens_handle* h = r1_handle(2, 4);
    REQUIRE(push(h, s) == ENS_OK);
    REQUIRE(ens_wait(h, -1) == ENS_OK);

    ens_status st{};
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.state == ENS_COMPLETE);
    CHECK(st.n_target == 4);
    CHECK(st.n_converged == 4);
    CHECK(st.n_evolving == 0);
    CHECK(st.n_failed_runs == 0);
    CHECK(st.data_version == 1);
    CHECK(st.best_fitness <= st.worst_member_fitness);
    CHECK(st.worst_member_fitness < 1.0);

    int n = 0;
    REQUIRE(ens_get_member_count(h, &n) == ENS_OK);
    REQUIRE(n == 4);
    for (int i = 0; i < n; ++i) {
        double f = -1;
        REQUIRE(ens_get_member_fitness(h, i, &f) == ENS_OK);
        CHECK(f >= 0);
        CHECK(f < 1.0);
    }
    double f = 0;
    CHECK(ens_get_member_fitness(h, 4, &f) == ENS_ERR_ARG);

    // Configuration is closed once the run has started.
    CHECK(ens_set_int(h, "ensemble.size", 3) == ENS_ERR_STATE);

    // A member's simulation follows the data it fits (F < 1: residuals within about one sigma on average).
    const char* sp[] = {"C_cell", "A_cell"};
    std::vector<double> out(s.times.size() * 2);
    REQUIRE(ens_simulate_member(h, 0, static_cast<int>(s.times.size()), s.times.data(), 2, sp, out.data()) == ENS_OK);
    CHECK(out[0] == doctest::Approx(0.0).epsilon(1e-6));  // C at t = 0, from the data's first value
    CHECK(out[1] == doctest::Approx(10.0));               // A at t = 0
    const double c_end = s.values[(s.times.size() - 1) * 3 + 2];
    CHECK(std::fabs(out[(s.times.size() - 1) * 2] - c_end) < 0.3 * c_end);
    const char* bad[] = {"nope"};
    CHECK(ens_simulate_member(h, 0, 1, s.times.data(), 1, bad, out.data()) == ENS_ERR_ARG);
    const double early[] = {-1.0};
    CHECK(ens_simulate_member(h, 0, 1, early, 1, sp, out.data()) == ENS_ERR_ARG);

    // Exports carry the member's provenance and import again.
    char* text = nullptr;
    REQUIRE(ens_export_member_antimony(h, 1, &text) == ENS_OK);
    const std::string t = text;
    ens_free(text);
    CHECK(t.find("rng.seed 7;") != std::string::npos);
    CHECK(t.find("slot 1;") != std::string::npos);
    CHECK(t.find("data version 1;") != std::string::npos);
    Model back;
    CHECK(import_antimony(t, "member", back).ok());

    // The member's parameters are the export's: the same names and exact values (the export writes values that read
    // back exactly), in the order of its Parameters section. Importing reorders them, so values are matched by name.
    int np = -1;
    char** names = nullptr;
    double* values = nullptr;
    REQUIRE(ens_get_member_parameters(h, 1, &np, &names, &values) == ENS_OK);
    REQUIRE(np == static_cast<int>(back.params.size()));
    REQUIRE(np > 0);
    size_t last = t.find("// Parameters.");
    REQUIRE(last != std::string::npos);
    for (int k = 0; k < np; ++k) {
        const std::string name = names[k];
        size_t j = 0;
        while (j < back.params.size() && back.params[j].name != name) ++j;
        REQUIRE(j < back.params.size());
        CHECK(values[k] == back.param_values[j]);
        const size_t at = t.find("\n  " + name + " = ", last);
        CHECK(at != std::string::npos);
        last = at;
    }
    ens_free(names);
    ens_free(values);
    CHECK(ens_get_member_parameters(h, 4, &np, &names, &values) == ENS_ERR_ARG);
    CHECK(ens_get_member_parameters(h, 1, nullptr, &names, &values) == ENS_ERR_ARG);
    ens_destroy(h);
}

TEST_CASE("the ensemble doesn't depend on the number of threads (batch mode)") {
    const Series s = r1_series();
    std::vector<std::vector<std::string>> results;
    for (int threads : {1, 3, 8}) {
        ens_handle* h = r1_handle(threads, 5);
        REQUIRE(push(h, s) == ENS_OK);
        REQUIRE(ens_wait(h, -1) == ENS_OK);
        results.push_back(exports(h));
        ens_destroy(h);
    }
    REQUIRE(results[0].size() == 5);
    CHECK(results[1] == results[0]);  // bitwise: the export writes every value with 17 digits
    CHECK(results[2] == results[0]);
}

TEST_CASE("the pool has exactly `threads` workers; 0 means all hardware threads") {
    const Series s = r1_series();
    EnsembleInputs in;
    REQUIRE(in.config.set("threads", int64_t{3}).ok());
    auto comps = std::make_shared<const std::vector<Compartment>>(std::vector<Compartment>{{"cell", 1.0}});
    auto lib = std::make_shared<ProcessLibrary>();
    REQUIRE(lib->load_text(templates_text(), "templates").ok());
    DataStore store;
    REQUIRE(store.set_species(s.species).ok());
    REQUIRE(store.push(Push{s.species, s.times, s.values, {}, {}}).ok());
    in.compartments = comps;
    in.library = lib;
    in.observed = s.species;
    in.data = store.current();
    {
        Ensemble e(in);
        CHECK(e.workers() == (threads_supported() ? 3 : 1));
    }
    REQUIRE(in.config.set("threads", int64_t{0}).ok());
    Ensemble e(in);
    if (threads_supported()) CHECK(e.workers() == static_cast<int>(std::max(1u, std::thread::hardware_concurrency())));
}

TEST_CASE("runs that hit run.max_generations restart; ensemble.max_failed_runs stops the handle") {
    const Series s = r1_series();
    ens_handle* h = r1_handle(2, 3);
    REQUIRE(ens_set_int(h, "run.max_generations", 2) == ENS_OK);
    REQUIRE(ens_set_double(h, "fitness.threshold", 1e-12) == ENS_OK);  // out of reach in 2 generations
    REQUIRE(ens_set_int(h, "ensemble.max_failed_runs", 7) == ENS_OK);
    REQUIRE(push(h, s) == ENS_OK);
    CHECK(ens_wait(h, -1) == ENS_ERR_STATE);
    CHECK(std::strstr(ens_last_error(h), "ensemble.max_failed_runs (7) reached") != nullptr);
    ens_status st{};
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.state == ENS_STOPPED);
    CHECK(st.n_failed_runs == 7);
    CHECK(st.n_converged == 0);
    int n = -1;
    REQUIRE(ens_get_member_count(h, &n) == ENS_OK);
    CHECK(n == 0);
    ens_destroy(h);
}

TEST_CASE("a restarted run uses the next attempt number") {
    // With room for one failure per slot, a slot whose first attempt fails converges on a later attempt; the
    // member's export names that attempt.
    const Series s = r1_series();
    ens_handle* h = r1_handle(2, 6);
    REQUIRE(ens_set_int(h, "run.max_generations", 12) == ENS_OK);
    REQUIRE(ens_set_int(h, "ensemble.max_failed_runs", 0) == ENS_OK);  // no limit
    REQUIRE(push(h, s) == ENS_OK);
    REQUIRE(ens_wait(h, -1) == ENS_OK);
    ens_status st{};
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.n_converged == 6);
    int restarted = 0;
    for (const auto& t : exports(h)) restarted += t.find("attempt 0;") == std::string::npos;
    CHECK(st.n_failed_runs > 0);  // 12 generations: some first attempts fail
    CHECK(restarted > 0);
    ens_destroy(h);
}

// Needs a second thread: WebAssembly without pthreads has none, and there ens_wait runs the work on the caller's
// thread until the ensemble completes or stops, so neither a timeout nor a concurrent ens_stop can interrupt it.
#if !defined(__EMSCRIPTEN__) || defined(__EMSCRIPTEN_PTHREADS__)
TEST_CASE("ens_stop and ens_destroy end a running ensemble promptly") {
    const Series s = r1_series();
    for (bool stop_first : {true, false}) {
        ens_handle* h = r1_handle(4, 8);
        REQUIRE(ens_set_double(h, "fitness.threshold", 1e-12) == ENS_OK);  // never converges
        REQUIRE(ens_set_int(h, "run.max_generations", 100000) == ENS_OK);
        REQUIRE(push(h, s) == ENS_OK);
        CHECK(ens_wait(h, 50) == ENS_TIMEOUT);
        ens_status st{};
        REQUIRE(ens_get_status(h, &st) == ENS_OK);
        CHECK(st.state == ENS_RUNNING);
        const auto t0 = std::chrono::steady_clock::now();
        if (stop_first) {
            REQUIRE(ens_stop(h) == ENS_OK);
            REQUIRE(ens_get_status(h, &st) == ENS_OK);
            CHECK(st.state == ENS_STOPPED);
            CHECK(ens_wait(h, 0) == ENS_ERR_STATE);
            CHECK(push(h, s) == ENS_ERR_STATE);
            REQUIRE(ens_stop(h) == ENS_OK);  // idempotent
        }
        ens_destroy(h);
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        CHECK(secs < 5.0);
    }
}

#endif

TEST_CASE("the first push checks the configuration; an error leaves the handle configurable") {
    const Series s = r1_series();
    ens_handle* h = ens_create();
    REQUIRE(ens_add_compartment(h, "cell", 1.0) == ENS_OK);
    const char* obs[] = {"A_cell", "B_cell", "C_cell"};
    REQUIRE(ens_set_observed_species(h, 3, obs) == ENS_OK);
    CHECK(push(h, s) == ENS_ERR_ARG);
    CHECK(std::strstr(ens_last_error(h), "no process library") != nullptr);
    ens_status st{};
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.state == ENS_CONFIGURING);
    CHECK(st.data_version == 0);
    int n = -1;
    CHECK(ens_get_member_count(h, &n) == ENS_OK);
    CHECK(n == 0);
    CHECK(ens_wait(h, 0) == ENS_ERR_STATE);

    REQUIRE(ens_load_process_library_string(h, templates_text().c_str()) == ENS_OK);
    REQUIRE(ens_set_string(h, "init.mode", "seed") == ENS_OK);
    CHECK(push(h, s) == ENS_ERR_ARG);
    CHECK(std::strstr(ens_last_error(h), "no seed model") != nullptr);
    ens_destroy(h);
}
