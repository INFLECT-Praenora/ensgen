// M7 scaling check (not a test): times one ensemble through the C API at several thread counts.
//
//   ensemble_bench <model.ant> <library.ant> <size> <threads>... [--seed N] [--random]
//
// The data are the model's own noise-free simulation at t = 0..20 (species marked `observed` in the model's
// @species annotations). By default the model, with every rate constant multiplied by 3, is the seed
// (init.mode = seed); --random starts from random models instead. Prints the wall time per thread count, the
// speedup over the first count, and whether the members are identical to the first count's.
#include "ensgen.h"

#include "engine.hpp"
#include "export.hpp"
#include "model.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        std::fprintf(stderr, "cannot read %s\n", path.c_str());
        std::exit(2);
    }
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

bool check(ens_handle* h, int rc, const char* what) {
    if (rc == ENS_OK) return true;
    std::fprintf(stderr, "%s: %s\n", what, ens_last_error(h));
    return false;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fprintf(stderr, "usage: ensemble_bench <model.ant> <library.ant> <size> <threads>... [--seed N] [--random]\n");
        return 2;
    }
    const std::string model_text = read_file(argv[1]);
    const std::string library_path = argv[2];
    const int size = std::atoi(argv[3]);
    std::vector<int> threads;
    int64_t seed = 1;
    bool random = false;
    for (int i = 4; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--seed" && i + 1 < argc) seed = std::atoll(argv[++i]);
        else if (a == "--random") random = true;
        else threads.push_back(std::atoi(argv[i]));
    }

    Model truth;
    Status st = import_antimony(model_text, argv[1], truth);
    if (!st.ok()) {
        std::fprintf(stderr, "%s\n", st.message.c_str());
        return 2;
    }
    std::vector<std::string> observed;
    for (const auto& s : truth.species)
        if (s.kind == SpeciesKind::Observed) observed.push_back(s.id);
    std::vector<double> times, y0, values;
    for (int k = 0; k <= 20; ++k) times.push_back(k);
    for (const auto& s : truth.species) y0.push_back(s.initial);
    Integrator integ;
    SimOptions o;
    o.rtol = 1e-10;
    o.atol = 1e-12;
    std::vector<double> traj;
    if (!integ.simulate(truth, y0, 0, times, traj, o).ok()) {
        std::fprintf(stderr, "the model doesn't simulate\n");
        return 2;
    }
    std::vector<int> idx;
    for (const auto& id : observed) idx.push_back(truth.find_species(id));
    for (size_t t = 0; t < times.size(); ++t)
        for (int j : idx) values.push_back(traj[t * truth.species.size() + static_cast<size_t>(j)]);

    Model seed_model = truth;
    for (auto& v : seed_model.param_values) v *= 3;
    const std::string seed_text = export_antimony(seed_model);

    double base = 0;
    std::vector<std::string> first;
    for (int th : threads) {
        ens_handle* h = ens_create();
        for (const auto& c : truth.compartments())
            if (!check(h, ens_add_compartment(h, c.name.c_str(), c.volume), "compartment")) return 1;
        std::vector<const char*> names;
        for (const auto& s : observed) names.push_back(s.c_str());
        if (!check(h, ens_set_observed_species(h, static_cast<int>(names.size()), names.data()), "observed")) return 1;
        if (!check(h, ens_load_process_library(h, library_path.c_str()), "library")) return 1;
        if (!random) {
            if (!check(h, ens_set_string(h, "init.mode", "seed"), "init.mode")) return 1;
            if (!check(h, ens_add_seed_model(h, seed_text.c_str()), "seed")) return 1;
        }
        ens_set_int(h, "ensemble.size", size);
        ens_set_int(h, "threads", th);
        ens_set_int(h, "rng.seed", seed);
        ens_timeseries ts{};
        ts.n_species = static_cast<int>(names.size());
        ts.species = names.data();
        ts.n_points = static_cast<int>(times.size());
        ts.times = times.data();
        ts.values = values.data();
        const auto t0 = std::chrono::steady_clock::now();
        if (!check(h, ens_push_data(h, &ts), "push")) return 1;
        const int rc = ens_wait(h, -1);
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        ens_status s{};
        ens_get_status(h, &s);
        std::vector<std::string> members;
        int n = 0;
        ens_get_member_count(h, &n);
        for (int i = 0; i < n; ++i) {
            char* text = nullptr;
            ens_export_member_antimony(h, i, &text);
            members.emplace_back(text ? text : "");
            ens_free(text);
        }
        if (first.empty()) {
            first = members;
            base = secs;
        }
        std::printf("threads %2d: %s, %d/%d members, %d failed runs, %.2f s, speedup %.2f, %s\n", th,
                    rc == ENS_OK ? "complete" : "not complete", s.n_converged, s.n_target, s.n_failed_runs, secs,
                    base / secs, members == first ? "identical" : "DIFFERENT");
        std::fflush(stdout);
        ens_destroy(h);
    }
    return 0;
}
