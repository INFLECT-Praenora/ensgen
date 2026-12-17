#include "engine.hpp"

#include <cvode/cvode.h>
#include <nvector/nvector_serial.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#include <algorithm>
#include <cmath>

namespace ensgen {

void ode_rhs(const Model& m, const double* conc, double* dcdt, double* rates, double* stack) {
    const size_t ns = m.species.size();
    std::fill(dcdt, dcdt + ns, 0.0);
    m.eval_rates(conc, rates, stack);
    for (size_t j = 0; j < m.reactions.size(); ++j) {
        const double amount_rate = rates[j] * m.reaction_volume[j];  // amount per time
        for (int k = m.stoich_start[j]; k < m.stoich_start[j + 1]; ++k)
            dcdt[m.stoich[k].species] += m.stoich[k].coeff * amount_rate;
    }
    for (size_t i = 0; i < ns; ++i) dcdt[i] /= m.species_volume[i];
}

const char* sim_status_name(SimStatus s) {
    switch (s) {
        case SimStatus::Ok: return "ok";
        case SimStatus::StepLimit: return "step limit";
        case SimStatus::NonFinite: return "non-finite value";
        case SimStatus::Negative: return "negative concentration";
        case SimStatus::SolverError: return "solver error";
        case SimStatus::BadInput: return "bad input";
        case SimStatus::Stopped: return "stopped";
    }
    return "?";
}

struct Integrator::Impl {
    void* mem = nullptr;
    N_Vector y = nullptr, ytmp = nullptr;
    SUNMatrix A = nullptr;
    SUNLinearSolver LS = nullptr;
    long n = -1;
    int creations = 0;
    long rhs_evals = 0;  // this simulation's
    long max_rhs_evals = 0;  // SimOptions::max_rhs_evals of this simulation (0: no limit)
    const Model* model = nullptr;
    std::vector<double> rates, stack;

    void release() {
        if (mem) CVodeFree(&mem);
        if (LS) SUNLinSolFree(LS);
        if (A) SUNMatDestroy(A);
        if (ytmp) N_VDestroy(ytmp);
        if (y) N_VDestroy(y);
        mem = nullptr;
        LS = nullptr;
        A = nullptr;
        y = ytmp = nullptr;
        n = -1;
    }
    ~Impl() { release(); }
};

namespace {

int rhs_callback(realtype, N_Vector y, N_Vector ydot, void* user_data) {
    auto* p = static_cast<Integrator::Impl*>(user_data);
    // Over the budget: unrecoverable, so CVODE returns at once. A single CVode call can otherwise go on for a very
    // long time (step retries with Jacobian updates on a stiff model), and a check between steps never runs.
    if (++p->rhs_evals > p->max_rhs_evals && p->max_rhs_evals > 0) return -1;
    const double* c = N_VGetArrayPointer(y);
    double* d = N_VGetArrayPointer(ydot);
    ode_rhs(*p->model, c, d, p->rates.data(), p->stack.data());
    const long n = static_cast<long>(p->model->species.size());
    for (long i = 0; i < n; ++i)
        if (!std::isfinite(d[i])) return 1;  // recoverable: CVODE retries with a smaller step, then fails
    return 0;
}

void silent(int, const char*, const char*, char*, void*) {}

}  // namespace

Integrator::Integrator() : impl_(std::make_unique<Impl>()) {}
Integrator::~Integrator() = default;
int Integrator::creations() const { return impl_->creations; }

SimResult Integrator::simulate(const Model& m, const std::vector<double>& y0, double t0,
                               const std::vector<double>& times, std::vector<double>& out, const SimOptions& opt,
                               const std::function<bool(size_t)>& on_output) {
    SimResult res;
    const long n = static_cast<long>(m.species.size());
    const size_t nt = times.size();
    out.assign(nt * static_cast<size_t>(n), 0.0);
    res.t_fail = t0;
    if (static_cast<long>(y0.size()) != n) {
        res.status = SimStatus::BadInput;
        return res;
    }
    for (size_t k = 0; k < nt; ++k)
        if (!std::isfinite(times[k]) || times[k] < t0 || (k > 0 && times[k] <= times[k - 1])) {
            res.status = SimStatus::BadInput;
            return res;
        }
    const double floor = -10 * opt.atol;
    auto check_state = [&](const double* c) {
        for (long i = 0; i < n; ++i) {
            if (!std::isfinite(c[i])) return SimStatus::NonFinite;
            if (c[i] < floor) return SimStatus::Negative;
        }
        return SimStatus::Ok;
    };
    if ((res.status = check_state(y0.data())) != SimStatus::Ok) return res;

    size_t next = 0;
    bool stop = false;
    auto emit = [&](const double* c) {
        std::copy(c, c + n, out.begin() + static_cast<std::ptrdiff_t>(next * static_cast<size_t>(n)));
        if (on_output && !on_output(next)) stop = true;
        ++next;
    };
    while (next < nt && times[next] == t0 && !stop) emit(y0.data());
    if (stop) {
        res.status = SimStatus::Stopped;
        res.t_fail = t0;
        return res;
    }
    if (next == nt || n == 0) return res;

    Impl& p = *impl_;
    p.model = &m;
    p.rates.resize(m.reactions.size());
    p.stack.resize(std::max<size_t>(m.stack_size(), 1));
    p.rhs_evals = 0;
    p.max_rhs_evals = opt.max_rhs_evals;
    auto fail = [&](SimStatus s, double t) {
        res.status = s;
        res.t_fail = t;
        res.rhs_evals = p.rhs_evals;
        return res;
    };

    // (Re)initialize CVODE: rebuild only when the number of species changes.
    if (p.n != n) {
        p.release();
        p.y = N_VNew_Serial(n);
        p.ytmp = N_VNew_Serial(n);
        if (!p.y || !p.ytmp) return fail(SimStatus::SolverError, t0);
        std::copy(y0.begin(), y0.end(), N_VGetArrayPointer(p.y));
        p.mem = CVodeCreate(CV_BDF);
        if (!p.mem || CVodeInit(p.mem, rhs_callback, t0, p.y) < 0) {
            p.release();
            return fail(SimStatus::SolverError, t0);
        }
        CVodeSetErrHandlerFn(p.mem, silent, nullptr);
        p.A = SUNDenseMatrix(n, n);
        p.LS = SUNLinSol_Dense(p.y, p.A);
        if (!p.A || !p.LS || CVodeSetLinearSolver(p.mem, p.LS, p.A) < 0) {
            p.release();
            return fail(SimStatus::SolverError, t0);
        }
        p.n = n;
        ++p.creations;
    } else {
        std::copy(y0.begin(), y0.end(), N_VGetArrayPointer(p.y));
        if (CVodeReInit(p.mem, t0, p.y) < 0) return fail(SimStatus::SolverError, t0);
    }
    const double t_end = times.back();
    if (CVodeSStolerances(p.mem, opt.rtol, opt.atol) < 0 || CVodeSetUserData(p.mem, &p) < 0 ||
        CVodeSetStopTime(p.mem, t_end) < 0 || CVodeSetMaxNumSteps(p.mem, opt.max_steps + 1) < 0)
        return fail(SimStatus::SolverError, t0);

    double t = t0;
    while (next < nt) {
        if (res.steps >= opt.max_steps) return fail(SimStatus::StepLimit, t);
        realtype tret = t;
        const int flag = CVode(p.mem, t_end, p.y, &tret, CV_ONE_STEP);
        if (flag < 0) {
            if (opt.max_rhs_evals > 0 && p.rhs_evals > opt.max_rhs_evals) return fail(SimStatus::StepLimit, t);
            switch (flag) {
                case CV_TOO_MUCH_WORK: return fail(SimStatus::StepLimit, t);
                case CV_RHSFUNC_FAIL:
                case CV_FIRST_RHSFUNC_ERR:
                case CV_REPTD_RHSFUNC_ERR:
                case CV_UNREC_RHSFUNC_ERR: return fail(SimStatus::NonFinite, t);
                default: return fail(SimStatus::SolverError, t);
            }
        }
        ++res.steps;
        const double* c = N_VGetArrayPointer(p.y);
        // Outputs inside (t, tret], from CVODE's interpolating polynomial.
        while (next < nt && times[next] <= tret) {
            if (times[next] == tret) {
                emit(c);
            } else {
                if (CVodeGetDky(p.mem, times[next], 0, p.ytmp) < 0) return fail(SimStatus::SolverError, tret);
                const double* ci = N_VGetArrayPointer(p.ytmp);
                SimStatus s = check_state(ci);
                if (s != SimStatus::Ok) return fail(s, times[next]);
                emit(ci);
            }
            if (stop) return fail(SimStatus::Stopped, times[next - 1]);
        }
        SimStatus s = check_state(c);
        if (s != SimStatus::Ok) return fail(s, tret);
        t = tret;
        if (tret >= t_end) break;
    }
    res.rhs_evals = p.rhs_evals;
    return res;
}

}  // namespace ensgen
