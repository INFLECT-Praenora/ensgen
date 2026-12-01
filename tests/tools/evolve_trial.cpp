// Experiment tool for the M6 acceptance runs (not a unit test): evolves a test model's structure from data
// simulated from it, several independent runs, and reports convergence, generations, time and whether the true
// structure was recovered.
//
//   evolve_trial DATA_DIR MODEL.ant RUNS [options]
//     --seed-perturbed F   start from the true structure with every parameter multiplied by F (default: random init)
//     --lm                 Levenberg-Marquardt after structural mutations
//     --threshold X        fitness.threshold (default 1)
//     --distance X         speciation.distance_threshold (default 0.7)
//     --init-reactions N   init.reactions (default 6)
//     --complexity X       fitness.complexity_weight (default 0)
//     --generations N      run.max_generations (default 2000)
//     --population N       population.size (default 100)
//     --print              print each best model's structure
//
// The library is the template part of tests/data/bianconi2012_pool.ant. Data: every observed species at
// t = 0, 1, ..., 20 without noise. "true structure" compares structural signatures (template, bound species,
// multipliers); "true topology" compares only which species each reaction consumes and produces, so an
// equivalent rate law (A_MM with a large Km for A_CONV) still counts.
#include "export.hpp"
#include "run.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

std::string slurp(const std::string& p) {
    std::ifstream f(p, std::ios::binary);
    std::stringstream s;
    s << f.rdbuf();
    return s.str();
}

std::set<std::string> topology(const Model& m) {
    std::set<std::string> t;
    for (const auto& r : m.reactions) {
        std::string s = reaction_signature(m, r);
        s = s.substr(s.find('{'));
        t.insert(s.substr(0, s.find(";i:")));
    }
    return t;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "usage: evolve_trial DATA_DIR MODEL.ant RUNS [options]\n");
        return 2;
    }
    const std::string dir = argv[1], model = argv[2];
    const int runs = std::atoi(argv[3]);
    RunSettings rs;
    MutationSettings ms;
    double perturb = 0;
    bool print = false;
    for (int i = 4; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&] { return i + 1 < argc ? std::atof(argv[++i]) : 0.0; };
        if (a == "--seed-perturbed") perturb = val();
        else if (a == "--lm") rs.lm = true;
        else if (a == "--threshold") rs.threshold = val();
        else if (a == "--distance") rs.distance_threshold = val();
        else if (a == "--init-reactions") ms.init_reactions = static_cast<int>(val());
        else if (a == "--complexity") rs.complexity_weight = val();
        else if (a == "--generations") rs.max_generations = static_cast<long>(val());
        else if (a == "--population") rs.population = static_cast<int>(val());
        else if (a == "--print") print = true;
        else {
            std::fprintf(stderr, "unknown option %s\n", a.c_str());
            return 2;
        }
    }

    std::string t = slurp(dir + "/bianconi2012_pool.ant");
    t = t.substr(0, t.find("// Curated processes ("));
    t = t.substr(0, t.rfind("// ==="));
    ProcessLibrary lib;
    if (!lib.load_text(t, "templates").ok()) return 1;
    Model truth;
    Status st = import_antimony(slurp(dir + "/models/" + model), model, truth);
    if (!st.ok()) {
        std::fprintf(stderr, "%s\n", st.message.c_str());
        return 1;
    }
    std::vector<std::string> obs;
    for (const auto& s : truth.species)
        if (s.kind == SpeciesKind::Observed) obs.push_back(s.id);
    std::vector<double> times, y0, out;
    for (int k = 0; k <= 20; ++k) times.push_back(k);
    for (const auto& s : truth.species) y0.push_back(s.initial);
    Integrator integ;
    SimOptions so;
    so.rtol = 1e-10;
    so.atol = 1e-12;
    if (!integ.simulate(truth, y0, 0, times, out, so).ok()) return 1;
    std::vector<double> vals;
    double mx = 0;
    for (size_t k = 0; k < times.size(); ++k)
        for (const auto& id : obs) {
            vals.push_back(out[k * truth.species.size() + static_cast<size_t>(truth.find_species(id))]);
            mx = std::max(mx, std::fabs(vals.back()));
        }
    DataStore store;
    store.set_species(obs);
    store.push(Push{obs, times, vals, {}, {}});
    FitnessData fd = prepare_fitness(store.current(), 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationContext ctx(lib, comps, obs, mx * 1e-3, mx * 1e3, ms);
    std::vector<Model> seeds;
    if (perturb > 0) {
        Model seed = truth;
        for (auto& v : seed.param_values) v = std::min(std::max(v * perturb, 1e-6), 1e7);
        for (size_t i = 0; i < seed.params.size(); ++i)
            seed.param_values[i] = std::min(std::max(seed.param_values[i], seed.params[i].lower), seed.params[i].upper);
        seeds.push_back(prepare_seed(seed, ctx));
    }

    const auto truth_sig = signature(truth);
    const auto truth_topo = topology(truth);
    int conv = 0, exact = 0, topo = 0;
    std::vector<double> secs, gens;
    for (int r = 0; r < runs; ++r) {
        Rng rng(Rng::run_seed(1, r, 0));
        size_t niches = 0, ng = 0;
        auto t0 = std::chrono::steady_clock::now();
        RunResult res = run_single(ctx, fd, rs, rng, integ, seeds, [&](const GenerationInfo& g) {
            niches += g.niches;
            ++ng;
        });
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        auto sig = signature(res.best);
        auto tp = topology(res.best);
        bool ex = res.converged && std::includes(sig.begin(), sig.end(), truth_sig.begin(), truth_sig.end());
        bool to = res.converged && std::includes(tp.begin(), tp.end(), truth_topo.begin(), truth_topo.end());
        conv += res.converged;
        exact += ex;
        topo += to;
        if (res.converged) {
            secs.push_back(sec);
            gens.push_back(static_cast<double>(res.generations));
        }
        std::printf("run %2d: %-9s F=%-10.3g generations=%-5ld %6.2f s  reactions=%-2zu true structure=%d "
                    "true topology=%d  LM calls=%-5ld mean niches=%.1f\n",
                    r, res.converged ? "converged" : "FAILED", res.fitness, res.generations, sec,
                    res.best.reactions.size(), ex, to, res.lm_calls, static_cast<double>(niches) / ng);
        if (print)
            for (const auto& x : sig) std::printf("        %s\n", x.c_str());
    }
    auto median = [](std::vector<double> v) {
        if (v.empty()) return 0.0;
        std::sort(v.begin(), v.end());
        return v[v.size() / 2];
    };
    std::printf("%s: converged %d/%d; true structure in %d, true topology in %d; per converged run: median %.1f "
                "generations, median %.2f s\n",
                model.c_str(), conv, runs, exact, topo, median(gens), median(secs));
    return 0;
}
