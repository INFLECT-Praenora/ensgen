// M3 acceptance tests for the ODE engine (spec sections 6 and 14).
#include "doctest.h"
#include "engine.hpp"
#include "export.hpp"

#include <cmath>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

Model load(const std::string& text) {
    Model m;
    Status s = import_antimony(text, "<test>", m);
    INFO(s.message);
    REQUIRE(s.ok());
    return m;
}

std::vector<double> initial(const Model& m) {
    std::vector<double> y;
    for (const auto& s : m.species) y.push_back(s.initial);
    return y;
}

std::vector<double> grid(double t_end, int n) {
    std::vector<double> t;
    for (int k = 0; k <= n; ++k) t.push_back(t_end * k / n);
    return t;
}

SimOptions tight() {
    SimOptions o;
    o.rtol = 1e-10;
    o.atol = 1e-14;
    o.max_steps = 100000;
    return o;
}

void check_rel(double got, double want, double tol) {
    CAPTURE(got);
    CAPTURE(want);
    CHECK(std::fabs(got - want) <= tol * std::fabs(want));
}

const char* kDecay = R"(model m
  compartment cell = 1
  species X_cell in cell = 3  // @species X observed 0 0
  // @reaction A_DEG
  J1: X_cell => ; J1_kd*X_cell
  J1_kd = 0.5  // @bounds 1e-06 1e+07
end
)";

const char* kChain = R"(model m
  compartment cell = 1
  species A_cell in cell = 10  // @species A observed 0 0
  species B_cell in cell = 0  // @species B observed 0 0
  species C_cell in cell = 0  // @species C observed 0 0
  // @reaction A_CONV
  J1: A_cell => B_cell; J1_k*A_cell
  // @reaction A_CONV
  J2: B_cell => C_cell; J2_k*B_cell
  J1_k = 0.5  // @bounds 1e-06 1e+07
  J2_k = 0.2  // @bounds 1e-06 1e+07
end
)";

const char* kLogistic = R"(model m
  compartment cell = 2
  species X_cell in cell = 0.1  // @species X observed 0 0
  // @reaction A_LOGIST
  J1: X_cell => 2 X_cell; cell*(J1_k*X_cell*(1 - X_cell/J1_Xmax))
  J1_k = 0.7  // @bounds 1e-06 1e+07
  J1_Xmax = 4  // @bounds 1e-06 1e+07
end
)";

// Two compartments of different volume: transport both ways and exchange, nothing made or destroyed.
const char* kTransport = R"(model m
  compartment blood = 5
  compartment tissue = 0.5
  species D_blood in blood = 20  // @species D observed 0 0
  species D_tissue in tissue = 0  // @species D hidden 0 0
  species R_tissue in tissue = 3  // @species R hidden 0 0
  // @reaction A_TRANS
  J1: D_blood => D_tissue; blood*(J1_k*D_blood)
  // @reaction A_TRANS
  J2: D_tissue => D_blood; tissue*(J2_k*D_tissue)
  // @reaction A_EXCH
  J3: D_tissue => R_tissue; tissue*(J3_k*(D_tissue - R_tissue))
  J1_k = 0.3  // @bounds 1e-06 1e+07
  J2_k = 0.8  // @bounds 1e-06 1e+07
  J3_k = 2.5  // @bounds 1e-06 1e+07
end
)";

// dX/dt = k X^2 blows up at t = 1/(k X0) = 1.
const char* kBlowUp = R"(model m
  compartment cell = 1
  species X_cell in cell = 2  // @species X observed 0 0
  // @reaction P_BLOWUP
  J1: => X_cell; J1_k*X_cell^2
  J1_k = 0.5  // @bounds 1e-06 1e+07
end
)";

// Zero-order removal drives X negative at t = 1.
const char* kNegative = R"(model m
  compartment cell = 1
  species X_cell in cell = 1  // @species X observed 0 0
  // @reaction P_ZERO
  J1: X_cell => ; J1_k
  J1_k = 1  // @bounds 1e-06 1e+07
end
)";

}  // namespace

TEST_CASE("right-hand side: amounts move between compartments, volumes cancel within one") {
    Model m = load(kTransport);
    std::vector<double> c = {20, 4, 3}, d(3), rates(m.reactions.size()), stack(m.stack_size());
    ode_rhs(m, c.data(), d.data(), rates.data(), stack.data());
    double j1 = 0.3 * 20 * 5, j2 = 0.8 * 4 * 0.5, j3 = 2.5 * (4 - 3) * 0.5;  // amount per time
    check_rel(d[0], (-j1 + j2) / 5, 1e-14);
    check_rel(d[1], (j1 - j2 - j3) / 0.5, 1e-14);
    check_rel(d[2], j3 / 0.5, 1e-14);
}

TEST_CASE("exponential decay matches the analytic solution within 1e-6 relative") {
    Model m = load(kDecay);
    Integrator integ;
    std::vector<double> t = grid(10, 40), out;
    REQUIRE(integ.simulate(m, initial(m), 0, t, out, tight()).ok());
    for (size_t k = 0; k < t.size(); ++k) check_rel(out[k], 3 * std::exp(-0.5 * t[k]), 1e-6);
}

TEST_CASE("linear chain A -> B -> C matches the analytic solution within 1e-6 relative") {
    Model m = load(kChain);
    Integrator integ;
    std::vector<double> t = grid(20, 40), out;
    REQUIRE(integ.simulate(m, initial(m), 0, t, out, tight()).ok());
    const double a0 = 10, k1 = 0.5, k2 = 0.2;
    for (size_t k = 1; k < t.size(); ++k) {
        double a = a0 * std::exp(-k1 * t[k]);
        double b = a0 * k1 / (k2 - k1) * (std::exp(-k1 * t[k]) - std::exp(-k2 * t[k]));
        double c = a0 - a - b;
        CAPTURE(t[k]);
        check_rel(out[3 * k + 0], a, 1e-6);
        check_rel(out[3 * k + 1], b, 1e-6);
        check_rel(out[3 * k + 2], c, 1e-6);
    }
}

TEST_CASE("logistic growth matches the analytic solution within 1e-6 relative") {
    Model m = load(kLogistic);
    Integrator integ;
    std::vector<double> t = grid(25, 50), out;
    REQUIRE(integ.simulate(m, initial(m), 0, t, out, tight()).ok());
    const double x0 = 0.1, k = 0.7, xmax = 4;
    for (size_t i = 0; i < t.size(); ++i) {
        double e = std::exp(k * t[i]);
        check_rel(out[i], xmax * x0 * e / (xmax + x0 * (e - 1)), 1e-6);
    }
}

TEST_CASE("two compartments of different volume: total amount conserved within 1e-9 relative") {
    Model m = load(kTransport);
    Integrator integ;
    std::vector<double> t = grid(30, 60), out;
    REQUIRE(integ.simulate(m, initial(m), 0, t, out, tight()).ok());
    const double total0 = 20 * 5 + 0 * 0.5 + 3 * 0.5;
    for (size_t k = 0; k < t.size(); ++k) {
        double total = out[3 * k] * 5 + out[3 * k + 1] * 0.5 + out[3 * k + 2] * 0.5;
        CAPTURE(t[k]);
        check_rel(total, total0, 1e-9);
    }
    CHECK(out[3 * 60 + 1] > 1.0);  // the drug did reach the tissue
}

TEST_CASE("failures are reported, not thrown, and leave the worker usable") {
    Integrator integ;
    Model decay = load(kDecay);
    std::vector<double> t = grid(10, 10), out;

    SUBCASE("blow-up") {
        Model m = load(kBlowUp);
        SimResult r = integ.simulate(m, initial(m), 0, grid(2, 20), out, tight());
        CHECK_FALSE(r.ok());
        CAPTURE(sim_status_name(r.status));
        CHECK(r.t_fail <= 1.0 + 1e-6);
    }
    SUBCASE("step limit") {
        Model m = load(kChain);
        SimOptions o = tight();
        o.max_steps = 5;
        SimResult r = integ.simulate(m, initial(m), 0, grid(100, 10), out, o);
        CHECK(r.status == SimStatus::StepLimit);
        CHECK(r.steps <= 5);
    }
    SUBCASE("right-hand-side evaluation limit (integrator.max_rhs_evals)") {
        Model m = load(kChain);
        SimOptions o = tight();
        o.max_rhs_evals = 0;  // no limit: count only
        SimResult full = integ.simulate(m, initial(m), 0, grid(100, 10), out, o);
        REQUIRE(full.ok());
        CHECK(full.rhs_evals >= full.steps);
        o.max_rhs_evals = full.rhs_evals / 2;
        SimResult r = integ.simulate(m, initial(m), 0, grid(100, 10), out, o);
        CHECK(r.status == SimStatus::StepLimit);
        CHECK(r.rhs_evals == o.max_rhs_evals + 1);  // stopped inside CVODE at the first evaluation over the limit
        o.max_rhs_evals = full.rhs_evals;
        CHECK(integ.simulate(m, initial(m), 0, grid(100, 10), out, o).ok());
    }
    SUBCASE("negative concentration") {
        Model m = load(kNegative);
        SimResult r = integ.simulate(m, initial(m), 0, grid(3, 30), out, tight());
        CHECK(r.status == SimStatus::Negative);
        // Found at the first output point or step end after X crosses zero at t = 1 (outputs every 0.1).
        CHECK(r.t_fail >= 1.0);
        CHECK(r.t_fail <= 1.1 + 1e-9);
    }
    SUBCASE("non-finite initial value") {
        std::vector<double> y0 = {NAN};
        CHECK(integ.simulate(decay, y0, 0, t, out, tight()).status == SimStatus::NonFinite);
    }
    SUBCASE("times not increasing") {
        CHECK(integ.simulate(decay, initial(decay), 0, {0, 2, 1}, out, tight()).status == SimStatus::BadInput);
        CHECK(integ.simulate(decay, initial(decay), 1, {0, 2}, out, tight()).status == SimStatus::BadInput);
    }
    // The same worker then runs a normal simulation correctly.
    REQUIRE(integ.simulate(decay, initial(decay), 0, t, out, tight()).ok());
    for (size_t k = 0; k < t.size(); ++k) check_rel(out[k], 3 * std::exp(-0.5 * t[k]), 1e-6);
}

TEST_CASE("one CVODE instance is reused, and rebuilt only when the number of species changes") {
    Integrator integ;
    Model decay = load(kDecay), blow = load(kBlowUp), chain = load(kChain);
    std::vector<double> out;
    REQUIRE(integ.simulate(decay, initial(decay), 0, grid(5, 5), out, tight()).ok());
    CHECK(integ.creations() == 1);
    integ.simulate(blow, initial(blow), 0, grid(0.5, 5), out, tight());  // also 1 species
    REQUIRE(integ.simulate(decay, initial(decay), 0, grid(5, 5), out, tight()).ok());
    CHECK(integ.creations() == 1);
    REQUIRE(integ.simulate(chain, initial(chain), 0, grid(5, 5), out, tight()).ok());
    CHECK(integ.creations() == 2);
}

TEST_CASE("output at t0 is the initial state; times may start after t0") {
    Model m = load(kDecay);
    Integrator integ;
    std::vector<double> out;
    REQUIRE(integ.simulate(m, {3}, 0, {0, 1}, out, tight()).ok());
    CHECK(out[0] == 3);
    REQUIRE(integ.simulate(m, {3}, 0, {2, 4}, out, tight()).ok());
    check_rel(out[0], 3 * std::exp(-1.0), 1e-6);
    check_rel(out[1], 3 * std::exp(-2.0), 1e-6);
}
