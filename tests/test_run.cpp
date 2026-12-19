// M5 acceptance tests for a single run (spec sections 7 and 14).
#include "doctest.h"
#include "export.hpp"
#include "run.hpp"

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

const ProcessLibrary& templates() {
    static ProcessLibrary lib = [] {
        ProcessLibrary l;
        // Templates only: the anonymous, transport and modifier entries of plbuild's pool.
        std::ifstream f(std::string(ENSGEN_TEST_DATADIR) + "/bianconi2012_pool.ant", std::ios::binary);
        std::stringstream ss;
        ss << f.rdbuf();
        std::string text = ss.str();
        text = text.substr(0, text.find("// Curated processes ("));  // the section header, not the file header
        text = text.substr(0, text.rfind("// ==="));
        REQUIRE(l.load_text(text, "templates").ok());
        return l;
    }();
    return lib;
}

Model r1_truth() {
    std::ifstream f(std::string(ENSGEN_TEST_DATADIR) + "/models/r1_chain.ant", std::ios::binary);
    std::stringstream ss;
    ss << f.rdbuf();
    Model m;
    REQUIRE(import_antimony(ss.str(), "r1", m).ok());
    return m;
}

// Noise-free data simulated from the true R1 model at t = 0, 1, ..., 20.
std::shared_ptr<const DataSet> r1_data(const Model& truth) {
    std::vector<double> t, y0, out;
    for (int k = 0; k <= 20; ++k) t.push_back(k);
    for (const auto& s : truth.species) y0.push_back(s.initial);
    Integrator integ;
    SimOptions o;
    o.rtol = 1e-10;
    o.atol = 1e-12;
    REQUIRE(integ.simulate(truth, y0, 0, t, out, o).ok());
    DataStore store;
    REQUIRE(store.set_species({"A_cell", "B_cell", "C_cell"}).ok());
    REQUIRE(store.push(Push{{"A_cell", "B_cell", "C_cell"}, t, out, {}, {}}).ok());
    return store.current();
}

RunSettings settings() {
    RunSettings s;
    s.population = 30;
    s.max_generations = 300;
    s.fitness.sim.max_steps = 5000;
    return s;
}

}  // namespace

TEST_CASE("parameter recovery: the true R1 structure with perturbed parameters converges below threshold") {
    Model truth = r1_truth();
    auto data = r1_data(truth);
    FitnessData fd = prepare_fitness(data, 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationContext ctx(templates(), comps, {"A_cell", "B_cell", "C_cell"}, 1e-3, 1e3, MutationSettings{});

    Model seed = truth;
    seed.param_values[0] *= 4;  // J1_k 0.5 -> 2
    seed.param_values[1] /= 5;  // J2_k 0.2 -> 0.04
    seed = prepare_seed(seed, ctx);
    Integrator integ;
    FitnessScratch scratch;
    const double f0 = fitness(seed, fd, integ, settings().fitness, scratch);
    CHECK(f0 > 10);  // the perturbed seed fits badly

    Rng rng(Rng::run_seed(1, 0, 0));
    RunResult r = run_single(ctx, fd, settings(), rng, integ, {seed});
    CHECK(r.converged);
    CHECK(r.fitness < 1.0);
    INFO("generations: ", r.generations);
    CHECK(validate_model(r.best, ctx) == "");
}

TEST_CASE("the same seed gives an identical run; a different seed gives a different run") {
    Model truth = r1_truth();
    FitnessData fd = prepare_fitness(r1_data(truth), 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationSettings ms;
    ms.structural_prob = 0.5;
    MutationContext ctx(templates(), comps, {"A_cell", "B_cell", "C_cell"}, 1e-3, 1e3, ms);
    RunSettings s = settings();
    s.population = 12;
    s.max_generations = 8;
    s.threshold = 1e-12;  // don't converge: run every generation

    auto run = [&](uint64_t seed, std::vector<double>& trace) {
        Rng rng(seed);
        Integrator integ;
        return run_single(ctx, fd, s, rng, integ, {}, [&](const GenerationInfo& g) { trace.push_back(g.best); });
    };
    std::vector<double> t1, t2, t3;
    RunResult a = run(Rng::run_seed(1, 0, 0), t1);
    RunResult b = run(Rng::run_seed(1, 0, 0), t2);
    RunResult c = run(Rng::run_seed(1, 0, 1), t3);
    CHECK(t1 == t2);
    CHECK(a.fitness == b.fitness);
    CHECK(a.generations == b.generations);
    CHECK(export_antimony(a.best) == export_antimony(b.best));
    CHECK((t1 != t3 || export_antimony(a.best) != export_antimony(c.best)));
    // The best fitness never gets worse: the run's best model always survives.
    for (size_t k = 1; k < t1.size(); ++k) CHECK(t1[k] <= t1[k - 1]);
}

TEST_CASE("a run that doesn't converge stops at the generation limit") {
    Model truth = r1_truth();
    FitnessData fd = prepare_fitness(r1_data(truth), 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationContext ctx(templates(), comps, {"A_cell", "B_cell", "C_cell"}, 1e-3, 1e3, MutationSettings{});
    RunSettings s = settings();
    s.population = 6;
    s.max_generations = 3;
    s.threshold = 0;
    Rng rng(5);
    Integrator integ;
    RunResult r = run_single(ctx, fd, s, rng, integ);
    CHECK_FALSE(r.converged);
    CHECK(r.generations == 3);
}

TEST_CASE("run.extra_generations: after first falling below the threshold the run goes on, and the member is no worse") {
    Model truth = r1_truth();
    FitnessData fd = prepare_fitness(r1_data(truth), 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationContext ctx(templates(), comps, {"A_cell", "B_cell", "C_cell"}, 1e-3, 1e3, MutationSettings{});
    Model seed = truth;
    seed.param_values[0] *= 1.2;  // fits, but not exactly
    seed = prepare_seed(seed, ctx);
    RunSettings s = settings();
    s.population = 10;
    s.complexity_weight = 0;  // member = the lowest F below the threshold
    Integrator integ;
    Rng r0(Rng::run_seed(1, 0, 0));
    RunResult first = run_single(ctx, fd, s, r0, integ, {seed});
    REQUIRE(first.converged);
    CHECK(first.generations == 0);  // the seed is already below the threshold
    s.extra_generations = 5;
    Rng r1(Rng::run_seed(1, 0, 0));
    RunResult later = run_single(ctx, fd, s, r1, integ, {seed});
    CHECK(later.converged);
    CHECK(later.generations == 5);
    CHECK(later.fitness <= first.fitness);
}

TEST_CASE("seed models must fit the handle") {
    Model truth = r1_truth();
    auto other = std::make_shared<const std::vector<Compartment>>(std::vector<Compartment>{{"cell", 2.0}});
    MutationContext ctx(templates(), other, {"A_cell"}, 1e-3, 1e3, MutationSettings{});
    CHECK_THROWS_AS(prepare_seed(truth, ctx), std::invalid_argument);  // volume differs
}

TEST_CASE("on convergence, the member is the converged model selection prefers: with a size penalty, the simpler") {
    Model truth = r1_truth();
    FitnessData fd = prepare_fitness(r1_data(truth), 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationContext ctx(templates(), comps, {"A_cell", "B_cell", "C_cell"}, 1e-3, 1e3, MutationSettings{});
    // Simple: the true structure, parameters off by 10% (F about 0.3, 2 parameters).
    Model simple = truth;
    simple.param_values[0] *= 1.1;
    simple = prepare_seed(simple, ctx);
    // Larger: the true model plus a negligible degradation of C (F about 0, 3 parameters).
    Model larger = truth;
    const ProcessEntry* deg = templates().find("A_DEG");
    REQUIRE(deg != nullptr);
    int c = larger.find_species("C_cell");
    larger.add_reaction("J3", "A_DEG", deg->rate, {c}, {{c, 1}}, {}, {{1e-6, 1e-6, 1e7}});
    larger = prepare_seed(larger, ctx);
    Integrator integ;
    FitnessScratch scratch;
    double fs = fitness(simple, fd, integ, settings().fitness, scratch);
    double fl = fitness(larger, fd, integ, settings().fitness, scratch);
    REQUIRE(fs < 1);
    REQUIRE(fl < fs);

    RunSettings s = settings();
    s.population = 2;  // just the two seeds
    Rng rng(1);
    s.complexity_weight = 0;
    RunResult r0 = run_single(ctx, fd, s, rng, integ, {simple, larger});
    CHECK(r0.converged);
    CHECK(r0.best.reactions.size() == 3);  // no penalty: lowest F
    s.complexity_weight = 100;
    RunResult r1 = run_single(ctx, fd, s, rng, integ, {simple, larger});
    CHECK(r1.converged);
    CHECK(r1.best.reactions.size() == 2);  // penalty: the simpler model that fits
    CHECK(r1.fitness == doctest::Approx(fs));
}

TEST_CASE("reduction drops a reaction the fit doesn't need and keeps the ones it needs") {
    Model truth = r1_truth();
    auto data = r1_data(truth);
    FitnessData fd = prepare_fitness(data, 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationContext ctx(templates(), comps, {"A_cell", "B_cell", "C_cell"}, 1e-3, 1e3, MutationSettings{});
    Integrator integ;
    FitnessScratch scratch;
    const FitnessOptions opt = settings().fitness;

    // The true model is already minimal: nothing can go.
    Model m = prepare_seed(truth, ctx);
    m.rebuild();
    double f = fitness(m, fd, integ, opt, scratch);
    REQUIRE(f < 1);
    CHECK(reduce_model(m, f, ctx, fd, integ, opt, 1.0) == 0);
    CHECK(m.reactions.size() == 2);

    // Add a degradation of C that is far too slow to matter: it is removed, the chain stays.
    const ProcessEntry* deg = templates().find("A_DEG");
    REQUIRE(deg != nullptr);
    const int c = m.find_species("C_cell");
    std::vector<ParamValue> v;
    for (const auto& p : deg->params) v.push_back({1e-6, p.lower, p.upper});
    m.add_reaction("J3", deg->id, deg->rate, {c}, {{c, 1}}, {}, v);
    m.rebuild();
    f = fitness(m, fd, integ, opt, scratch);
    REQUIRE(f < 1);
    CHECK(reduce_model(m, f, ctx, fd, integ, opt, 1.0) == 1);
    CHECK(m.reactions.size() == 2);
    CHECK(m.find_reaction("J3") < 0);
    CHECK(f < 1);
}

TEST_CASE("a member's export starts from the data's first values and reproduces the fitted trajectory") {
    // Fitness starts each observed species at its first data value (init.observed_from_data), whatever the model's
    // own initial value is. The member must carry those values, or its export starts elsewhere (spec section 12).
    Model truth = r1_truth();
    FitnessData fd = prepare_fitness(r1_data(truth), 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationContext ctx(templates(), comps, {"A_cell", "B_cell", "C_cell"}, 1e-3, 1e3, MutationSettings{});
    Model seed = truth;
    for (auto& s : seed.species) s.initial *= 7;  // not what the data start from
    seed.param_values[0] *= 2;
    seed = prepare_seed(seed, ctx);

    Rng rng(Rng::run_seed(1, 0, 0));
    Integrator integ;
    RunResult r = run_single(ctx, fd, settings(), rng, integ, {seed});
    REQUIRE(r.converged);
    for (size_t i = 0; i < 3; ++i) {
        const int j = r.best.find_species(fd.data->species[i]);
        REQUIRE(j >= 0);
        CHECK(r.best.species[static_cast<size_t>(j)].initial == fd.first[i]);
    }
    // Read the export back and simulate it from its own initial values: same F as the run reported.
    Model back;
    REQUIRE(import_antimony(export_antimony(r.best), "member", back).ok());
    FitnessOptions own = settings().fitness;
    own.observed_from_data = false;
    FitnessScratch scratch;
    CHECK(fitness(back, fd, integ, own, scratch) == doctest::Approx(r.fitness).epsilon(1e-9));
}

TEST_CASE("run.max_rhs_evals abandons a run once its simulations have done that much work") {
    Model truth = r1_truth();
    FitnessData fd = prepare_fitness(r1_data(truth), 0.1);
    auto comps = std::make_shared<const std::vector<Compartment>>(truth.compartments());
    MutationContext ctx(templates(), comps, {"A_cell", "B_cell", "C_cell"}, 1e-3, 1e3, MutationSettings{});
    RunSettings s = settings();
    s.population = 8;
    s.threshold = 0;  // never converges
    auto run = [&](long long budget) {
        s.max_rhs_evals = budget;
        Rng rng(Rng::run_seed(3, 0, 0));
        Integrator integ;
        return run_single(ctx, fd, s, rng, integ);
    };
    RunResult unlimited = run(0);
    CHECK(unlimited.generations == s.max_generations);
    CHECK_FALSE(unlimited.work_limit);
    CHECK(unlimited.simulations > 0);
    CHECK(unlimited.rhs_evals >= unlimited.sim_steps);
    // A budget of a tenth of that stops early, just past the budget, and the same way every time.
    const long long budget = unlimited.rhs_evals / 10;
    RunResult a = run(budget), b = run(budget);
    CHECK(a.work_limit);
    CHECK_FALSE(a.converged);
    CHECK(a.generations < unlimited.generations);
    CHECK(a.rhs_evals > budget);
    CHECK(a.generations == b.generations);
    CHECK(export_antimony(a.best) == export_antimony(b.best));
}
