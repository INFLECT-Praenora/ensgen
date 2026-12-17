// Streaming lifecycle (spec section 8; milestone M8): pushes during a run, re-scoring, keep / resume / replace,
// completion on the latest data, and deterministic pushes.
#include "doctest.h"
#include "ensgen.h"

#include "data.hpp"
#include "engine.hpp"
#include "ensemble.hpp"
#include "export.hpp"

#include <chrono>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace ensgen;

namespace {

std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

std::string templates_text() {
    std::string text = read_file(std::string(ENSGEN_TEST_DATADIR) + "/bianconi2012_pool.ant");
    text = text.substr(0, text.find("// Curated processes ("));
    return text.substr(0, text.rfind("// ==="));
}

std::string r1_text() { return read_file(std::string(ENSGEN_TEST_DATADIR) + "/models/r1_chain.ant"); }

std::string r1_seed_text() {
    std::string s = r1_text();
    s.replace(s.find("J1_k = 0.5"), 10, "J1_k = 2");
    s.replace(s.find("J2_k = 0.2"), 10, "J2_k = 0.04");
    return s;
}

const std::vector<std::string> kSpecies{"A_cell", "B_cell", "C_cell"};

// R1's noise-free data at t = 0..20, with J1_k multiplied by `j1` (1: the truth).
std::shared_ptr<const DataSet> r1_data(double j1, std::vector<double>* times = nullptr, std::vector<double>* values = nullptr) {
    Model truth;
    REQUIRE(import_antimony(r1_text(), "r1", truth).ok());
    truth.param_values[0] *= j1;
    std::vector<double> t, y0, out;
    for (int k = 0; k <= 20; ++k) t.push_back(k);
    for (const auto& sp : truth.species) y0.push_back(sp.initial);
    Integrator integ;
    SimOptions o;
    o.rtol = 1e-10;
    o.atol = 1e-12;
    REQUIRE(integ.simulate(truth, y0, 0, t, out, o).ok());
    if (times) *times = t;
    if (values) *values = out;
    DataStore store;
    REQUIRE(store.set_species(kSpecies).ok());
    REQUIRE(store.push(Push{kSpecies, t, out, {}, {}}).ok());
    return store.current();
}

// The same data under a given version number (as the data store would number later pushes).
std::shared_ptr<const DataSet> as_version(std::shared_ptr<const DataSet> d, int64_t v) {
    auto c = std::make_shared<DataSet>(*d);
    c->version = v;
    return c;
}

std::shared_ptr<const ProcessLibrary> library() {
    static auto lib = [] {
        auto l = std::make_shared<ProcessLibrary>();
        REQUIRE(l->load_text(templates_text(), "templates").ok());
        return std::shared_ptr<const ProcessLibrary>(l);
    }();
    return lib;
}

EnsembleInputs inputs(int size, int threads) {
    EnsembleInputs in;
    REQUIRE(in.config.set("ensemble.size", int64_t{size}).ok());
    REQUIRE(in.config.set("threads", int64_t{threads}).ok());
    REQUIRE(in.config.set("population.size", int64_t{20}).ok());
    REQUIRE(in.config.set("run.max_generations", int64_t{300}).ok());
    REQUIRE(in.config.set("init.mode", std::string("seed")).ok());
    REQUIRE(in.config.set("rng.seed", int64_t{11}).ok());
    // Tighter than the default 1 so that the new data in these tests moves every member out of the band it was in
    // (at F < 1 one member fitted both the old data and data with A converting ten times faster).
    REQUIRE(in.config.set("fitness.threshold", 0.05).ok());
    in.compartments = std::make_shared<const std::vector<Compartment>>(std::vector<Compartment>{{"cell", 1.0}});
    in.library = library();
    in.observed = kSpecies;
    Model seed;
    REQUIRE(import_antimony(r1_seed_text(), "seed", seed).ok());
    seed.set_compartments(in.compartments);
    in.seeds.push_back(seed);
    in.data = r1_data(1.0);
    return in;
}

// Every member scored on the newest data and below the threshold there, checked independently of the ensemble.
void check_members_on(const Ensemble& e, std::shared_ptr<const DataSet> latest, double threshold) {
    const FitnessData fd = prepare_fitness(latest, 0.1);
    Integrator integ;
    FitnessScratch scratch;
    const auto ms = e.members();
    REQUIRE(ms.size() == static_cast<size_t>(e.status().n_target));
    for (const auto& m : ms) {
        CHECK(m.data->data->version == latest->version);
        CHECK(m.fitness < threshold);
        CHECK(fitness(m.model, fd, integ, e.run_settings().fitness, scratch) == doctest::Approx(m.fitness));
    }
}

}  // namespace

TEST_CASE("new data: members still below fitness.threshold are kept") {
    Ensemble e(inputs(4, 2));
    e.start();
    REQUIRE(e.wait(-1));
    REQUIRE(e.status().state == EnsembleState::Complete);
    const auto before = e.members();
    auto v2 = as_version(r1_data(1.0), 2);  // the same values: nothing changes
    e.push(v2);
    REQUIRE(e.wait(-1));
    const EnsembleStatus st = e.status();
    CHECK(st.state == EnsembleState::Complete);
    CHECK(st.data_version == 2);
    CHECK(st.kept == 4);
    CHECK(st.resumed == 0);
    CHECK(st.replaced == 0);
    const auto after = e.members();
    for (size_t i = 0; i < after.size(); ++i) CHECK(after[i].attempt == before[i].attempt);
    check_members_on(e, v2, 0.05);
}

TEST_CASE("new data: members between the thresholds resume and recover") {
    EnsembleInputs in = inputs(4, 2);
    REQUIRE(in.config.set("fitness.kill_threshold", 1e12).ok());
    Ensemble e(in);
    e.start();
    REQUIRE(e.wait(-1));
    const auto before = e.members();
    auto v2 = as_version(r1_data(10.0), 2);  // A converts ten times faster: every member's F goes over 0.05
    e.push(v2);
    REQUIRE(e.wait(-1));
    const EnsembleStatus st = e.status();
    CHECK(st.state == EnsembleState::Complete);
    CHECK(st.resumed == 4);
    CHECK(st.replaced == 0);
    CHECK(st.resume_failures == 0);
    const auto after = e.members();
    for (size_t i = 0; i < after.size(); ++i) CHECK(after[i].attempt == before[i].attempt + 1);  // the resumed run
    check_members_on(e, v2, 0.05);
}

TEST_CASE("new data: members at or above fitness.kill_threshold are replaced by fresh runs") {
    EnsembleInputs in = inputs(4, 2);
    REQUIRE(in.config.set("fitness.kill_threshold", 0.05).ok());  // = threshold: no band to resume in
    Ensemble e(in);
    e.start();
    REQUIRE(e.wait(-1));
    auto v2 = as_version(r1_data(10.0), 2);
    e.push(v2);
    // COMPLETE goes back to RUNNING with the push, and is reported again only once every member fits v2.
    CHECK(e.status().state == EnsembleState::Running);
    REQUIRE(e.wait(-1));
    const EnsembleStatus st = e.status();
    CHECK(st.state == EnsembleState::Complete);
    CHECK(st.replaced == 4);
    CHECK(st.resumed == 0);
    check_members_on(e, v2, 0.05);
}

TEST_CASE("a resumed run that hits run.resume_max_generations is replaced by a fresh run") {
    EnsembleInputs in = inputs(3, 2);
    REQUIRE(in.config.set("fitness.kill_threshold", 1e12).ok());
    REQUIRE(in.config.set("run.resume_max_generations", int64_t{1}).ok());  // too short to recover
    Ensemble e(in);
    e.start();
    REQUIRE(e.wait(-1));
    auto v2 = as_version(r1_data(10.0), 2);
    e.push(v2);
    REQUIRE(e.wait(-1));
    const EnsembleStatus st = e.status();
    CHECK(st.state == EnsembleState::Complete);
    CHECK(st.resumed == 3);
    CHECK(st.resume_failures > 0);
    check_members_on(e, v2, 0.05);
}

TEST_CASE("runs switch to new data at their next generation boundary") {
    EnsembleInputs in = inputs(2, 2);
    REQUIRE(in.config.set("debug.push_at_generation", std::vector<int64_t>{3}).ok());
    Ensemble e(in);
    auto v2 = as_version(r1_data(10.0), 2);
    e.push(v2);  // queued before start: takes effect at each slot's generation 3
    e.start();
    REQUIRE(e.wait(-1));
    check_members_on(e, v2, 0.05);
}

TEST_CASE("deterministic pushes (debug.push_at_generation) give identical ensembles for any thread count") {
    std::vector<double> t, v1, v2, v3;
    r1_data(1.0, &t, &v1);
    r1_data(2.0, &t, &v2);
    r1_data(3.0, &t, &v3);
    std::vector<std::vector<std::string>> results;
    for (int threads : {1, 4, 1}) {
        ens_handle* h = ens_create();
        REQUIRE(ens_add_compartment(h, "cell", 1.0) == ENS_OK);
        const char* obs[] = {"A_cell", "B_cell", "C_cell"};
        REQUIRE(ens_set_observed_species(h, 3, obs) == ENS_OK);
        REQUIRE(ens_load_process_library_string(h, templates_text().c_str()) == ENS_OK);
        REQUIRE(ens_set_string(h, "init.mode", "seed") == ENS_OK);
        REQUIRE(ens_add_seed_model(h, r1_seed_text().c_str()) == ENS_OK);
        REQUIRE(ens_set_int(h, "population.size", 20) == ENS_OK);
        REQUIRE(ens_set_int(h, "ensemble.size", 4) == ENS_OK);
        REQUIRE(ens_set_int(h, "threads", threads) == ENS_OK);
        REQUIRE(ens_set_double(h, "fitness.kill_threshold", 50.0) == ENS_OK);
        REQUIRE(ens_set_string(h, "debug.push_at_generation", "4,9") == ENS_OK);
        for (auto* vals : {&v1, &v2, &v3}) {
            ens_timeseries ts{3, obs, static_cast<int>(t.size()), t.data(), vals->data(), nullptr, nullptr};
            REQUIRE(ens_push_data(h, &ts) == ENS_OK);
            if (vals == &v1) CHECK(ens_wait(h, 30) == ENS_TIMEOUT);  // waits for every listed push before starting
        }
        REQUIRE(ens_wait(h, -1) == ENS_OK);
        int n = 0;
        REQUIRE(ens_get_member_count(h, &n) == ENS_OK);
        REQUIRE(n == 4);
        std::vector<std::string> ex;
        for (int i = 0; i < n; ++i) {
            char* text = nullptr;
            REQUIRE(ens_export_member_antimony(h, i, &text) == ENS_OK);
            ex.emplace_back(text);
            ens_free(text);
            CHECK(ex.back().find("data version 3;") != std::string::npos);
        }
        results.push_back(ex);
        ens_destroy(h);
    }
    CHECK(results[1] == results[0]);
    CHECK(results[2] == results[0]);
}

// Needs a second thread: WebAssembly without pthreads has none, and there ens_wait runs the work on the caller's
// thread until the ensemble completes or stops, so neither a timeout nor a concurrent ens_stop can interrupt it.
#if !defined(__EMSCRIPTEN__) || defined(__EMSCRIPTEN_PTHREADS__)
TEST_CASE("pushes from a second host thread while runs are going") {
    std::vector<double> t, base;
    r1_data(1.0, &t, &base);
    ens_handle* h = ens_create();
    REQUIRE(ens_add_compartment(h, "cell", 1.0) == ENS_OK);
    const char* obs[] = {"A_cell", "B_cell", "C_cell"};
    REQUIRE(ens_set_observed_species(h, 3, obs) == ENS_OK);
    REQUIRE(ens_load_process_library_string(h, templates_text().c_str()) == ENS_OK);
    REQUIRE(ens_set_string(h, "init.mode", "seed") == ENS_OK);
    REQUIRE(ens_add_seed_model(h, r1_seed_text().c_str()) == ENS_OK);
    REQUIRE(ens_set_int(h, "population.size", 20) == ENS_OK);
    REQUIRE(ens_set_int(h, "ensemble.size", 6) == ENS_OK);
    REQUIRE(ens_set_int(h, "threads", 3) == ENS_OK);
    ens_timeseries ts{3, obs, static_cast<int>(t.size()), t.data(), base.data(), nullptr, nullptr};
    REQUIRE(ens_push_data(h, &ts) == ENS_OK);

    std::thread pusher([&] {
        for (double j1 : {1.5, 2.0, 2.5}) {
            std::vector<double> tt, vals;
            r1_data(j1, &tt, &vals);
            ens_timeseries p{3, obs, static_cast<int>(tt.size()), tt.data(), vals.data(), nullptr, nullptr};
            CHECK(ens_push_data(h, &p) == ENS_OK);
            ens_status s{};
            CHECK(ens_get_status(h, &s) == ENS_OK);
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    });
    pusher.join();
    REQUIRE(ens_wait(h, -1) == ENS_OK);
    ens_status st{};
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.state == ENS_COMPLETE);
    CHECK(st.data_version == 4);
    CHECK(st.n_converged == 6);
    int n = 0;
    REQUIRE(ens_get_member_count(h, &n) == ENS_OK);
    for (int i = 0; i < n; ++i) {
        char* text = nullptr;
        REQUIRE(ens_export_member_antimony(h, i, &text) == ENS_OK);
        CHECK(std::strstr(text, "data version 4;") != nullptr);
        ens_free(text);
    }
    ens_destroy(h);
}

#endif
