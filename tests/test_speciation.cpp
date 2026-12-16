// M6 tests for speciation, offspring allocation, and stagnation (spec sections 7 and 14).
#include "doctest.h"
#include "export.hpp"
#include "run.hpp"

#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

using Sig = std::vector<std::string>;
const double inf = std::numeric_limits<double>::infinity();

size_t total(const std::vector<size_t>& v) { return std::accumulate(v.begin(), v.end(), size_t{0}); }

}  // namespace

TEST_CASE("assign_niches: by distance to the carried-over representative") {
    // Four structures: a and b differ in 1 of 4 reactions (distance 2/4 = 0.5), c shares nothing with a.
    Sig a = {"r1", "r2", "r3", "r4"}, b = {"r1", "r2", "r3", "r5"}, c = {"x1", "x2"};
    std::vector<Sig> pop = {a, b, c, a};
    int next = 0;

    std::vector<Niche> n0;
    assign_niches(n0, pop, 0.0, next);  // threshold 0: one niche per distinct structure
    CHECK(n0.size() == 3);
    CHECK(n0[0].members == std::vector<size_t>{0, 3});

    std::vector<Niche> n1;
    next = 0;
    assign_niches(n1, pop, 0.5, next);  // a and b together, c apart
    REQUIRE(n1.size() == 2);
    CHECK(n1[0].members == std::vector<size_t>{0, 1, 3});
    CHECK(n1[1].members == std::vector<size_t>{2});

    std::vector<Niche> n2;
    next = 0;
    assign_niches(n2, pop, 2.0, next);  // the distance is at most 2 (disjoint structures): one niche
    CHECK(n2.size() == 1);

    // Representatives carry over: next generation, b alone still joins niche 0 (founded by a), and a niche
    // left empty is dropped.
    assign_niches(n1, {b, b}, 0.5, next);
    REQUIRE(n1.size() == 1);
    CHECK(n1[0].id == 0);
    CHECK(n1[0].representative == a);
}

TEST_CASE("stagnation: a niche without improvement is removed after the limit, unless it holds the best model") {
    std::vector<Niche> niches(2);
    niches[0].members = {0, 1};
    niches[1].members = {2, 3};
    std::vector<double> f = {5, 6, 2, 3};  // model 2 is the best
    CHECK(update_stagnation(niches, f, 3, 2) == 0);  // first generation: both improve from +inf
    for (int g = 0; g < 2; ++g) CHECK(update_stagnation(niches, f, 3, 2) == 0);
    CHECK(niches[0].stagnant == 2);
    CHECK(update_stagnation(niches, f, 3, 2) == 1);  // third stagnant generation: niche 0 goes
    CHECK(niches[0].removed);
    CHECK_FALSE(niches[1].removed);                   // just as stagnant, but it holds the best model
    CHECK(niches[1].stagnant == 3);
    // Improvement resets the count and brings the niche back; niche 1 no longer holds the best and goes.
    f[0] = 1;
    CHECK(update_stagnation(niches, f, 3, 0) == 1);
    CHECK(niches[0].stagnant == 0);
    CHECK_FALSE(niches[0].removed);
    CHECK(niches[1].removed);
}

TEST_CASE("allocate_offspring: proportional to mean 1/(1+F), sums to the population, none to removed niches") {
    std::vector<Niche> niches(3);
    niches[0].members = {0, 1};  // mean 1/(1+F) = (1/2 + 1/4)/2 = 0.375
    niches[1].members = {2};     // 1/(1+0) = 1
    niches[2].members = {3};     // F = inf: 0
    std::vector<double> f = {1, 3, 0, inf};
    auto c = allocate_offspring(niches, f, 11);
    CHECK(total(c) == 11);
    CHECK(c[0] == 3);  // 11 x 0.375/1.375 = 3.0
    CHECK(c[1] == 8);  // 8.0
    CHECK(c[2] == 0);
    niches[1].removed = true;
    c = allocate_offspring(niches, f, 11);
    CHECK(c == std::vector<size_t>{11, 0, 0});
    // All failed: equal shares.
    niches[1].removed = false;
    c = allocate_offspring(niches, {inf, inf, inf, inf}, 9);
    CHECK(c == std::vector<size_t>{3, 3, 3});
}

TEST_CASE("niche counts in a run stay within bounds, and a run keeps its best model") {
    std::ifstream lf(std::string(ENSGEN_TEST_DATADIR) + "/bianconi2012_pool.ant", std::ios::binary);
    std::stringstream ls;
    ls << lf.rdbuf();
    std::string text = ls.str();
    text = text.substr(0, text.find("// Curated processes ("));
    text = text.substr(0, text.rfind("// ==="));
    ProcessLibrary lib;
    REQUIRE(lib.load_text(text, "templates").ok());
    std::ifstream mf(std::string(ENSGEN_TEST_DATADIR) + "/models/r1_chain.ant", std::ios::binary);
    std::stringstream ms;
    ms << mf.rdbuf();
    Model truth;
    REQUIRE(import_antimony(ms.str(), "r1", truth).ok());
    std::vector<double> t, y0, out;
    for (int k = 0; k <= 10; ++k) t.push_back(2.0 * k);
    for (const auto& s : truth.species) y0.push_back(s.initial);
    Integrator integ;
    REQUIRE(integ.simulate(truth, y0, 0, t, out, SimOptions{}).ok());
    DataStore store;
    REQUIRE(store.set_species({"A_cell", "B_cell", "C_cell"}).ok());
    REQUIRE(store.push(Push{{"A_cell", "B_cell", "C_cell"}, t, out, {}, {}}).ok());
    FitnessData fd = prepare_fitness(store.current(), 0.1);
    MutationContext ctx(lib, std::make_shared<const std::vector<Compartment>>(truth.compartments()),
                        {"A_cell", "B_cell", "C_cell"}, 1e-2, 1e4, MutationSettings{});

    for (double threshold : {0.0, 0.5, 2.0}) {
        CAPTURE(threshold);
        RunSettings s;
        s.population = 20;
        s.max_generations = 15;
        s.threshold = 0;  // run every generation
        s.distance_threshold = threshold;
        s.target_niches = 0;  // fixed threshold
        s.stagnation_generations = 3;
        Rng rng(9);
        std::vector<GenerationInfo> info;
        RunResult r = run_single(ctx, fd, s, rng, integ, {}, [&](const GenerationInfo& g) { info.push_back(g); });
        REQUIRE(info.size() == 16);
        for (size_t k = 0; k < info.size(); ++k) {
            CHECK(info[k].niches >= 1);
            CHECK(info[k].niches <= 20);
            if (k > 0) CHECK(info[k].best <= info[k - 1].best);  // the best model survives
            if (threshold == 2.0) CHECK(info[k].niches == 1);
        }
        CHECK(r.generations == 15);
    }

    SUBCASE("adaptive threshold moves toward the target niche count") {
        RunSettings s;
        s.population = 20;
        s.max_generations = 40;
        s.threshold = 0;
        s.stagnation_generations = 1000;
        s.distance_threshold = 2.0;  // one niche at first
        s.target_niches = 5;
        s.threshold_step = 0.1;
        Rng rng(9);
        std::vector<GenerationInfo> info;
        run_single(ctx, fd, s, rng, integ, {}, [&](const GenerationInfo& g) { info.push_back(g); });
        REQUIRE(info.size() == 41);
        CHECK(info[0].distance_threshold == 2.0);
        CHECK(info[0].niches == 1);
        CHECK(info[1].distance_threshold < 2.0);  // too few niches: the threshold drops
        double lo = 2.0;
        for (const auto& g : info) {
            CHECK(g.distance_threshold >= 0.1 - 1e-12);
            lo = std::min(lo, g.distance_threshold);
        }
        CHECK(lo < 2.0);
        CHECK(info.back().niches > 1);
    }
}
