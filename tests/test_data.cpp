// M4 acceptance tests for the data store and fitness (spec sections 7, 8 and 14).
#include "doctest.h"
#include "data.hpp"
#include "ensgen.h"
#include "export.hpp"

#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

const double NaN = std::numeric_limits<double>::quiet_NaN();

Model load_file(const std::string& name) {
    std::ifstream f(std::string(ENSGEN_TEST_DATADIR) + "/models/" + name, std::ios::binary);
    std::stringstream ss;
    ss << f.rdbuf();
    Model m;
    Status s = import_antimony(ss.str(), name, m);
    INFO(s.message);
    REQUIRE(s.ok());
    return m;
}

// X decays at rate 0.5 from X0 = 3; Y is constant (converted from nothing at rate 0) - two observed species.
const char* kDecay = R"(model m
  compartment cell = 1
  species X_cell in cell = 3  // @species X observed 0 0
  species Y_cell in cell = 2  // @species Y observed 0 0
  // @reaction A_DEG
  J1: X_cell => ; J1_kd*X_cell
  // @reaction A_CONV
  J2: Y_cell => X_cell; J2_k*Y_cell
  J1_kd = 0.5  // @bounds 1e-06 1e+07
  J2_k = 1e-300  // @bounds 1e-306 1
end
)";

Model decay() {
    Model m;
    REQUIRE(import_antimony(kDecay, "decay", m).ok());
    return m;
}

FitnessOptions tight() {
    FitnessOptions o;
    o.sim.rtol = 1e-11;
    o.sim.atol = 1e-14;
    o.sim.max_steps = 100000;
    return o;
}

double F(const Model& m, const DataStore& store, double rel_sigma = 0.1, bool from_data = true) {
    FitnessData fd = prepare_fitness(store.current(), rel_sigma);
    Integrator integ;
    FitnessScratch s;
    FitnessOptions o = tight();
    o.observed_from_data = from_data;
    return fitness(m, fd, integ, o, s);
}

Push push(std::vector<std::string> sp, std::vector<double> t, std::vector<double> v, std::vector<double> sigma = {},
          std::vector<uint8_t> missing = {}) {
    return Push{std::move(sp), std::move(t), std::move(v), std::move(sigma), std::move(missing)};
}

}  // namespace

TEST_CASE("F = 0 for data simulated from the model itself without noise") {
    for (const char* name : {"r1_chain.ant", "r3_two_compartments.ant", "r5_regulated.ant", "bianconi2012.ant"}) {
        CAPTURE(name);
        Model m = load_file(name);
        std::vector<std::string> obs;
        for (const auto& s : m.species)
            if (s.kind == SpeciesKind::Observed) obs.push_back(s.id);
        std::vector<double> times, y0, out;
        for (int k = 0; k <= 12; ++k) times.push_back(2.5 * k);
        for (const auto& s : m.species) y0.push_back(s.initial);
        Integrator integ;
        REQUIRE(integ.simulate(m, y0, 0, times, out, tight().sim).ok());
        std::vector<double> values;
        for (size_t k = 0; k < times.size(); ++k)
            for (const auto& id : obs) values.push_back(out[k * m.species.size() + m.find_species(id)]);
        DataStore store;
        REQUIRE(store.set_species(obs).ok());
        REQUIRE(store.push(push(obs, times, values)).ok());
        CHECK(F(m, store) == 0.0);
    }
}

TEST_CASE("F matches a hand-computed value: default sigma, given sigma, missing values") {
    Model m = decay();
    auto x = [](double t) { return 3 * std::exp(-0.5 * t); };
    DataStore store;
    REQUIRE(store.set_species({"X_cell", "Y_cell"}).ok());

    SUBCASE("default sigma = 0.1 x max |d| per species") {
        // X data: 3.0 at t=0 (exact), 1.9 at t=1, 0.8 at t=2; Y data: 2, 2.2, 1.8.
        REQUIRE(store.push(push({"X_cell", "Y_cell"}, {0, 1, 2}, {3.0, 2.0, 1.9, 2.2, 0.8, 1.8})).ok());
        double sx = 0.1 * 3.0, sy = 0.1 * 2.2;
        double want = (0 + std::pow((x(1) - 1.9) / sx, 2) + std::pow((x(2) - 0.8) / sx, 2) +
                       0 + std::pow((2 - 2.2) / sy, 2) + std::pow((2 - 1.8) / sy, 2)) /
                      6;
        CHECK(F(m, store) == doctest::Approx(want).epsilon(1e-8));
    }
    SUBCASE("sigma given with the data") {
        REQUIRE(store.push(push({"X_cell", "Y_cell"}, {0, 1, 2}, {3.0, 2.0, 1.9, 2.2, 0.8, 1.8},
                                {0.5, 0.25, 0.4, 0.1, 0.2, 0.3})).ok());
        double want = (0 + std::pow((x(1) - 1.9) / 0.4, 2) + std::pow((x(2) - 0.8) / 0.2, 2) +
                       0 + std::pow((2 - 2.2) / 0.1, 2) + std::pow((2 - 1.8) / 0.3, 2)) /
                      6;
        CHECK(F(m, store) == doctest::Approx(want).epsilon(1e-8));
    }
    SUBCASE("missing values are left out of the sum and of M") {
        REQUIRE(store.push(push({"X_cell", "Y_cell"}, {0, 1, 2}, {3.0, 2.0, 1.9, 99, 0.8, 1.8}, {},
                                {0, 0, 0, 1, 0, 0})).ok());
        double sx = 0.1 * 3.0, sy = 0.1 * 2.0;  // the missing 99 doesn't count toward the maximum either
        double want = (0 + std::pow((x(1) - 1.9) / sx, 2) + std::pow((x(2) - 0.8) / sx, 2) + 0 +
                       std::pow((2 - 1.8) / sy, 2)) /
                      5;
        CHECK(F(m, store) == doctest::Approx(want).epsilon(1e-8));
    }
    SUBCASE("observed species start at their first data value") {
        REQUIRE(store.push(push({"X_cell"}, {0, 2}, {4.0, 4.0 * std::exp(-1.0)})).ok());
        CHECK(F(m, store) < 1e-12);                  // starts at 4 from the data: fits
        CHECK(F(m, store, 0.1, false) > 1.0);         // starts at the model's 3: doesn't
    }
    SUBCASE("a species that is zero throughout gets sigma = rel_sigma") {
        REQUIRE(store.push(push({"X_cell", "Y_cell"}, {0}, {0.0, 0.0})).ok());
        Model z = decay();
        // Y starts at 0 from the data; no residual. With from_data off, Y stays at 2: ((2 - 0)/0.1)^2 / 2.
        CHECK(F(z, store, 0.1, false) == doctest::Approx((std::pow(3 / 0.1, 2) + std::pow(2 / 0.1, 2)) / 2));
    }
}

TEST_CASE("pushing the same data twice, or every point twice, leaves F unchanged") {
    Model m = decay();
    Push p = push({"X_cell", "Y_cell"}, {0, 1, 3, 5}, {3.1, 2.0, 1.7, 2.1, 0.7, 1.9, 0.3, 2.05});
    DataStore once;
    REQUIRE(once.set_species({"X_cell", "Y_cell"}).ok());
    REQUIRE(once.push(p).ok());
    const double f1 = F(m, once);
    CHECK(f1 > 0);

    DataStore twice = once;
    REQUIRE(twice.push(p).ok());
    CHECK(twice.version() == 2);
    CHECK(F(m, twice) == f1);

    Push doubled = p;
    doubled.times.insert(doubled.times.end(), p.times.begin(), p.times.end());
    doubled.values.insert(doubled.values.end(), p.values.begin(), p.values.end());
    DataStore dup;
    REQUIRE(dup.set_species({"X_cell", "Y_cell"}).ok());
    REQUIRE(dup.push(doubled).ok());
    CHECK(dup.current()->n_times() == 4);
    CHECK(F(m, dup) == f1);
}

TEST_CASE("merge rules: replace at an existing time, append at a new one, version increments") {
    DataStore store;
    REQUIRE(store.set_species({"A", "B"}).ok());
    CHECK(store.version() == 0);
    REQUIRE(store.push(push({"A", "B"}, {0, 1}, {1, 10, 2, 20})).ok());
    CHECK(store.version() == 1);

    // B only at t = 1 (replace), and a new time 0.5 (inserted in order).
    REQUIRE(store.push(push({"B"}, {1, 0.5}, {25, 15})).ok());
    CHECK(store.version() == 2);
    auto v2 = store.current();  // a worker's reference to version 2
    const DataSet& d = *v2;
    CHECK(d.times == std::vector<double>{0, 0.5, 1});
    CHECK(d.values[d.at(2, 0)] == 2);   // A at t=1 kept
    CHECK(d.values[d.at(2, 1)] == 25);  // B at t=1 replaced
    CHECK(d.values[d.at(1, 1)] == 15);
    CHECK(d.missing[d.at(1, 0)] == 1);  // A has no value at t=0.5

    // A missing point doesn't erase an existing value; sigma replaces with the value.
    REQUIRE(store.push(push({"A", "B"}, {0}, {0, 11}, {1, 0.5}, {1, 0})).ok());
    auto v3 = store.current();
    const DataSet& e = *v3;
    CHECK(e.version == 3);
    CHECK(e.values[e.at(0, 0)] == 1);
    CHECK(std::isnan(e.sigma[e.at(0, 0)]));
    CHECK(e.values[e.at(0, 1)] == 11);
    CHECK(e.sigma[e.at(0, 1)] == 0.5);

    // Older versions are untouched: a worker holding one keeps reading the same data.
    CHECK(d.version == 2);
    CHECK(d.values[d.at(0, 1)] == 10);
}

TEST_CASE("unknown species names and mismatched array sizes are rejected, and change nothing") {
    DataStore store;
    CHECK(store.push(push({"A"}, {0}, {1})).code == ENS_ERR_STATE);  // no observed species yet
    REQUIRE(store.set_species({"A", "B"}).ok());
    REQUIRE(store.push(push({"A", "B"}, {0}, {1, 2})).ok());
    struct Bad {
        Push p;
        const char* message;
    };
    const std::vector<Bad> bad = {
        {push({"C"}, {0}, {1}), "unknown species 'C'"},
        {push({"A", "A"}, {0}, {1, 2}), "appears twice"},
        {push({"A", "B"}, {0, 1}, {1, 2, 3}), "expected 2 points x 2 species"},
        {push({"A"}, {0}, {1}, {1, 2}), "sigma must have the same shape"},
        {push({"A"}, {0}, {1}, {}, {0, 1}), "missing must have the same shape"},
        {push({"A"}, {NaN}, {1}), "not finite"},
        {push({"A"}, {0}, {NaN}), "mark it missing"},
        {push({"A"}, {0}, {1}, {0}), "sigma of 'A'"},
        {push({}, {0}, {}), "no species"},
        {push({"A"}, {}, {}), "no time points"},
    };
    for (const auto& b : bad) {
        CAPTURE(b.message);
        Status s = store.push(b.p);
        CHECK(s.code == ENS_ERR_ARG);
        CHECK(s.message.find(b.message) != std::string::npos);
    }
    CHECK(store.version() == 1);
    // NaN is fine where the point is marked missing.
    CHECK(store.push(push({"A"}, {2}, {NaN}, {}, {1})).ok());
    CHECK(store.set_species({"A"}).code == ENS_ERR_STATE);  // can't change after data
}

TEST_CASE("F is +inf when the model lacks an observed species or the simulation fails") {
    Model m = decay();
    DataStore store;
    REQUIRE(store.set_species({"X_cell", "Z_cell"}).ok());
    REQUIRE(store.push(push({"X_cell", "Z_cell"}, {0, 1}, {3, 1, 2, 1})).ok());
    CHECK(std::isinf(F(m, store)));

    // A failed simulation: a step budget of one step.
    DataStore one;
    REQUIRE(one.set_species({"X_cell"}).ok());
    REQUIRE(one.push(push({"X_cell"}, {0, 1, 2, 3}, {3, 2, 1, 0.5})).ok());
    FitnessData fd = prepare_fitness(one.current(), 0.1);
    Integrator integ;
    FitnessScratch scratch;
    FitnessOptions o = tight();
    o.sim.max_steps = 1;
    CHECK(std::isinf(fitness(m, fd, integ, o, scratch)));

    // A negative first data value no longer fails: the species starts at 0 (noisy data near zero).
    DataStore neg;
    REQUIRE(neg.set_species({"X_cell"}).ok());
    REQUIRE(neg.push(push({"X_cell"}, {0, 1}, {-1, 1})).ok());
    CHECK(std::isfinite(F(m, neg)));
}

TEST_CASE("size penalty is for selection only") {
    Model m = decay();
    DataStore store;
    REQUIRE(store.set_species({"X_cell"}).ok());
    REQUIRE(store.push(push({"X_cell"}, {0, 1, 2, 3}, {3, 2, 1, 0.5})).ok());
    FitnessData fd = prepare_fitness(store.current(), 0.1);
    CHECK(penalized_fitness(1.5, m, fd, 0.0) == 1.5);
    CHECK(penalized_fitness(1.5, m, fd, 0.2) == doctest::Approx(1.5 + 0.2 * 2 / 4.0));
}

TEST_CASE("C API: observed species, data request, push") {
    ens_handle* h = ens_create();
    double t[] = {0, 1, 2};
    double v[] = {1, 10, 2, 20, 3, 30};
    const char* both[] = {"A_cell", "B_cell"};
    ens_timeseries ts{2, both, 3, t, v, nullptr, nullptr};

    CHECK(ens_push_data(h, &ts) == ENS_ERR_STATE);  // observed species not set
    CHECK(ens_set_observed_species(h, 0, both) == ENS_ERR_ARG);
    const char* dup[] = {"A_cell", "A_cell"};
    CHECK(ens_set_observed_species(h, 2, dup) == ENS_ERR_ARG);
    REQUIRE(ens_set_observed_species(h, 2, both) == ENS_OK);

    REQUIRE(ens_set_double(h, "data.t_end", 48) == ENS_OK);
    REQUIRE(ens_set_int(h, "data.n_points", 7) == ENS_OK);
    ens_data_request req{};
    REQUIRE(ens_get_data_request(h, &req) == ENS_OK);
    REQUIRE(req.n_species == 2);
    CHECK(std::strcmp(req.species[0], "A_cell") == 0);
    CHECK(std::strcmp(req.species[1], "B_cell") == 0);
    CHECK(req.t_start == 0);
    CHECK(req.t_end == 48);
    CHECK(req.n_points == 7);

    // Pushes that fail change nothing (checked before the run starts, which the first good push does).
    const char* unknown[] = {"A_cell", "C_cell"};
    ens_timeseries bad{2, unknown, 3, t, v, nullptr, nullptr};
    CHECK(ens_push_data(h, &bad) == ENS_ERR_ARG);
    CHECK(std::strstr(ens_last_error(h), "unknown species 'C_cell'") != nullptr);
    ens_timeseries no_values{2, both, 3, t, nullptr, nullptr, nullptr};
    CHECK(ens_push_data(h, &no_values) == ENS_ERR_ARG);
    ens_timeseries zero{2, both, 0, t, v, nullptr, nullptr};
    CHECK(ens_push_data(h, &zero) == ENS_ERR_ARG);
    CHECK(ens_push_data(h, nullptr) == ENS_ERR_ARG);
    ens_status st{};
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.data_version == 0);

    REQUIRE(ens_add_compartment(h, "cell", 1.0) == ENS_OK);
    REQUIRE(ens_load_process_library(h, ENSGEN_TEST_DATADIR "/bianconi2012_pool.ant") == ENS_OK);
    REQUIRE(ens_set_int(h, "ensemble.size", 1) == ENS_OK);
    REQUIRE(ens_set_int(h, "threads", 1) == ENS_OK);
    REQUIRE(ens_push_data(h, &ts) == ENS_OK);
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.data_version == 1);
    CHECK(st.state != ENS_CONFIGURING);
    REQUIRE(ens_push_data(h, &ts) == ENS_OK);  // a new data version for the running ensemble
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.data_version == 2);
    CHECK(ens_push_data(h, &bad) == ENS_ERR_ARG);
    REQUIRE(ens_get_status(h, &st) == ENS_OK);
    CHECK(st.data_version == 2);
    ens_destroy(h);
}

TEST_CASE("a negative first data value starts the species at 0") {
    // Noisy data of a species near zero can be negative; a simulation can't start there.
    DataStore store;
    REQUIRE(store.set_species({"A_cell", "B_cell"}).ok());
    REQUIRE(store.push(Push{{"A_cell", "B_cell"}, {0, 1}, {10, -0.3, 8, 0.5}, {}, {}}).ok());
    FitnessData fd = prepare_fitness(store.current(), 0.1);
    CHECK(fd.first[0] == 10);
    CHECK(fd.first[1] == 0);
}

TEST_CASE("fitness.horizon: a model that fits the data but fails past them gets F = +inf") {
    // dX/dt = 0.04 X^2 from X = 1: X = 1 / (1 - 0.04 t), which blows up at t = 25, after the data (t = 0 to 20).
    const char* kBlowup = R"(model m
  compartment cell = 1
  species X_cell in cell = 1  // @species X observed 0 0
  // @reaction A_SYN
  J1: => X_cell; J1_k*X_cell*X_cell
  J1_k = 0.04  // @bounds 1e-06 1e+07
end
)";
    Model m;
    REQUIRE(import_antimony(kBlowup, "blowup", m).ok());
    std::vector<double> t, v;
    for (int k = 0; k <= 20; ++k) {
        t.push_back(k);
        v.push_back(1 / (1 - 0.04 * k));
    }
    DataStore store;
    REQUIRE(store.set_species({"X_cell"}).ok());
    REQUIRE(store.push(push({"X_cell"}, t, v)).ok());
    FitnessData fd = prepare_fitness(store.current(), 0.1);
    Integrator integ;
    FitnessScratch s;
    FitnessOptions o = tight();
    const double f0 = fitness(m, fd, integ, o, s);
    CHECK(f0 < 1e-6);  // fits the data
    o.horizon = 4;      // to t = 24: still before the blow-up
    CHECK(fitness(m, fd, integ, o, s) == doctest::Approx(f0).epsilon(1e-9));
    o.horizon = 10;     // to t = 30: past it
    CHECK(fitness(m, fd, integ, o, s) == std::numeric_limits<double>::infinity());
}
