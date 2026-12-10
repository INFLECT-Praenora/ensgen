// Experiment tool for the M6 acceptance runs (not a unit test): evolves a test model's structure from data
// simulated from it, several independent runs, and reports convergence, generations, time, whether the true
// structure was recovered, and throughput (usable models per minute, the evaluation metric).
//
//   evolve_trial DATA_DIR MODEL.ant RUNS [options]
//     --seed-perturbed F   start from the true structure with every parameter multiplied by F (default: random init)
//     --threshold X        fitness.threshold (default 0.01)
//     --sigma X            absolute sigma for every data point (default 1); 0 = 10% of each species' maximum
//     --generations N      run.max_generations                  (library default)
//     --rtol X, --atol X   integrator.rtol and integrator.atol  (library default)
//     --population N       population.size                      (library default)
//     --distance X         speciation.distance_threshold        (library default)
//     --stagnation N       speciation.stagnation_generations    (library default)
//     --complexity X       fitness.complexity_weight            (library default)
//     --early-stop         fitness.early_stop on                (library default off)
//     --init-reactions N   init.reactions                       (library default)
//     --structural X       mutate.structural.prob               (library default)
//     --per-param X        mutate.param.per_param_prob          (library default)
//     --param-scale X      mutate.param.scale                   (library default)
//     --param-span X       mutate.new_param.span                (library default)
//     --new-hidden X       mutate.new_hidden_species.prob       (library default)
//     --remove-weight X    mutate.remove_reaction.weight        (library default)
//     --rebind X           mutate.rebind.weight                 (library default)
//     --max-hidden N       network.max_hidden_species           (library default)
//     --max-steps N        integrator.max_steps                 (library default)
//     --seed N             master seed (default 1); run r uses Rng::run_seed(N, r, 0)
//     --trace N            print the best F and niche count every N generations
//     --print              print each best model's structure
//     --export DIR         write each run's best model to DIR/run_NN.ant (DIR must exist)
//     --library FILE       process library file, relative to DATA_DIR (default: the 16 templates, see below)
//     --templates          with --library, also include the 16 templates
//
// Defaults for the first, noise-free test set (decided 2026-12-03): sigma 1 and threshold 0.01, so a usable model's
// root-mean-square error is below 0.1 in the data's units. These differ from the library's defaults
// (fitness.rel_sigma 0.1, fitness.threshold 1), which are meant for data with noise. Everything else uses the
// library defaults, which were set from the R2 experiments on 2026-12-07.
//
// The library is the template part of tests/data/bianconi2012_pool.ant unless --library is given. Data: every observed species at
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
    rs.threshold = 0.01;
    double perturb = 0, sigma = 1;
    bool print = false;
    uint64_t seed0 = 1;
    long trace = 0;
    std::string export_dir, library_file;
    bool with_templates = false;
    for (int i = 4; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&] { return i + 1 < argc ? std::atof(argv[++i]) : 0.0; };
        if (a == "--seed-perturbed") perturb = val();
        else if (a == "--threshold") rs.threshold = val();
        else if (a == "--distance") rs.distance_threshold = val();
        else if (a == "--init-reactions") ms.init_reactions = static_cast<int>(val());
        else if (a == "--complexity") rs.complexity_weight = val();
        else if (a == "--generations") rs.max_generations = static_cast<long>(val());
        else if (a == "--population") rs.population = static_cast<int>(val());
        else if (a == "--sigma") sigma = val();
        else if (a == "--param-span") ms.new_param_span = val();
        else if (a == "--structural") ms.structural_prob = val();
        else if (a == "--max-hidden") ms.max_hidden = static_cast<int>(val());
        else if (a == "--stagnation") rs.stagnation_generations = static_cast<int>(val());
        else if (a == "--per-param") ms.per_param_prob = val();
        else if (a == "--param-scale") ms.param_scale = val();
        else if (a == "--new-hidden") ms.new_hidden_prob = val();
        else if (a == "--rebind") ms.weights[6] = val();
        else if (a == "--remove-weight") ms.weights[1] = val();
        else if (a == "--trace") trace = static_cast<long>(val());
        else if (a == "--early-stop") rs.early_stop = true;
        else if (a == "--rtol") rs.fitness.sim.rtol = val();
        else if (a == "--atol") rs.fitness.sim.atol = val();
        else if (a == "--max-steps") rs.fitness.sim.max_steps = static_cast<long>(val());
        else if (a == "--seed") seed0 = static_cast<uint64_t>(val());
        else if (a == "--print") print = true;
        else if (a == "--export" && i + 1 < argc) export_dir = argv[++i];
        else if (a == "--library" && i + 1 < argc) library_file = argv[++i];
        else if (a == "--templates") with_templates = true;
        else {
            std::fprintf(stderr, "unknown option %s\n", a.c_str());
            return 2;
        }
    }

    std::string t = slurp(dir + "/bianconi2012_pool.ant");
    t = t.substr(0, t.find("// Curated processes ("));
    t = t.substr(0, t.rfind("// ==="));
    if (!library_file.empty()) t = (with_templates ? t + "\n" : std::string()) + slurp(dir + "/" + library_file);
    ProcessLibrary lib;
    Status st = lib.load_text(t, library_file.empty() ? "templates" : library_file);
    if (!st.ok()) {
        std::fprintf(stderr, "%s\n", st.message.c_str());
        return 1;
    }
    Model truth;
    st = import_antimony(slurp(dir + "/models/" + model), model, truth);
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
    std::vector<double> sigmas;
    if (sigma > 0) sigmas.assign(vals.size(), sigma);
    store.push(Push{obs, times, vals, sigmas, {}});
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
    double total_sec = 0;
    for (int r = 0; r < runs; ++r) {
        Rng rng(Rng::run_seed(seed0, r, 0));
        size_t niches = 0, ng = 0;
        auto t0 = std::chrono::steady_clock::now();
        RunResult res = run_single(ctx, fd, rs, rng, integ, seeds, [&](const GenerationInfo& g) {
            niches += g.niches;
            ++ng;
            if (trace > 0 && g.generation % trace == 0)
                std::printf("    gen %5ld best F %.4g niches %zu\n", g.generation, g.best, g.niches);
        });
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        total_sec += sec;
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
                    "true topology=%d  mean niches=%.1f\n",
                    r, res.converged ? "converged" : "FAILED", res.fitness, res.generations, sec,
                    res.best.reactions.size(), ex, to, static_cast<double>(niches) / ng);
        if (print)
            for (const auto& x : sig) std::printf("        %s\n", x.c_str());
        if (!export_dir.empty()) {
            char name[32];
            std::snprintf(name, sizeof name, "/run_%02d.ant", r);
            std::ofstream(export_dir + name, std::ios::binary) << export_antimony(res.best);
        }
    }
    auto median = [](std::vector<double> v) {
        if (v.empty()) return 0.0;
        std::sort(v.begin(), v.end());
        return v[v.size() / 2];
    };
    std::printf("%s: converged %d/%d; true structure in %d, true topology in %d; per converged run: median %.1f "
                "generations, median %.2f s\n",
                model.c_str(), conv, runs, exact, topo, median(gens), median(secs));
    // Throughput, the evaluation metric: usable (converged) models per minute of run time, failed runs included.
    // Runs are sequential on one thread, so this is per core.
    std::printf("throughput: %d usable models in %.1f s = %.2f per minute per core (%.1f s per usable model)\n", conv,
                total_sec, total_sec > 0 ? 60.0 * conv / total_sec : 0.0, conv > 0 ? total_sec / conv : 0.0);
    return 0;
}
