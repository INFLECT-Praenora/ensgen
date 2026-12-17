// ODE evaluation and integration (spec section 6).
#pragma once

#include "model.hpp"

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace ensgen {

// Right-hand side: dC_i/dt = (1/V_i) sum_j N_ij r_j(C, p) V_rxn(j). `rates` needs one double per reaction and
// `stack` model.stack_size() doubles. Allocates nothing.
void ode_rhs(const Model& m, const double* conc, double* dcdt, double* rates, double* stack);

struct SimOptions {
    double rtol = 1e-4;    // integrator.rtol
    double atol = 1e-7;    // integrator.atol
    long max_steps = 5000; // integrator.max_steps: step budget for the whole simulation
    // integrator.max_rhs_evals (not in the spec): right-hand-side evaluations allowed for the whole simulation,
    // difference-quotient Jacobians included; more is a StepLimit failure. 0: no limit. Steps alone don't bound the
    // work: a single CVode call on a stiff model was seen running for hours without completing a step.
    long max_rhs_evals = 50000;
};

enum class SimStatus {
    Ok,
    StepLimit,    // more than max_steps steps or max_rhs_evals right-hand-side evaluations
    NonFinite,    // NaN or Inf in the state or the right-hand side
    Negative,     // a concentration below -10 x atol
    SolverError,  // any other CVODE failure (error test or convergence failures, step size underflow)
    BadInput,     // times not increasing, or the first time before t0
    Stopped,      // the caller's on_output returned false
};
const char* sim_status_name(SimStatus s);

// A failed simulation: fitness +inf (spec section 6). Never an exception.
struct SimResult {
    SimStatus status = SimStatus::Ok;
    double t_fail = 0;  // time reached when the simulation failed
    long steps = 0;     // CVODE steps taken
    long rhs_evals = 0; // right-hand-side evaluations, those for the difference-quotient Jacobian included
    bool ok() const { return status == SimStatus::Ok; }
};

// One CVODE instance, owned by one worker thread and reused for every simulation it runs: CVodeReInit
// between simulations, rebuilt only when the number of species changes.
class Integrator {
public:
    Integrator();
    ~Integrator();
    Integrator(const Integrator&) = delete;
    Integrator& operator=(const Integrator&) = delete;

    // Integrates from t0 with initial concentrations y0 (one per species) and writes the state at each of
    // `times` (increasing, >= t0) into out, row-major times x species. A time equal to t0 gives y0.
    // BDF, dense direct solver, CVODE's difference-quotient Jacobian.
    // on_output (optional) is called with the index of each output time once its row is written; returning false
    // stops the simulation (status Stopped).
    SimResult simulate(const Model& m, const std::vector<double>& y0, double t0, const std::vector<double>& times,
                       std::vector<double>& out, const SimOptions& opt,
                       const std::function<bool(size_t)>& on_output = {});

    // Number of times CVODE memory was created (for tests of reuse).
    int creations() const;

    struct Impl;  // CVODE state; defined in engine.cpp so SUNDIALS headers stay out of this one

private:
    std::unique_ptr<Impl> impl_;
};

}  // namespace ensgen
