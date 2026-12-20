// Data store (spec section 8) and fitness (spec section 7).
#pragma once

#include "config.hpp"  // Status
#include "engine.hpp"
#include "model.hpp"

#include <limits>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace ensgen {

// One immutable version of the full dataset. Workers hold a shared_ptr to the version they use, so a push
// never changes data that is being read.
struct DataSet {
    int64_t version = 0;
    std::vector<std::string> species;  // the observed species, in the order they were set
    std::vector<double> times;         // increasing
    // Row-major times x species. A point with missing = 1 has no value; value and sigma are then unused.
    std::vector<double> values;
    std::vector<double> sigma;         // NaN where the data gave no sigma (the default sigma applies)
    std::vector<uint8_t> missing;

    size_t n_times() const { return times.size(); }
    size_t n_species() const { return species.size(); }
    size_t at(size_t k, size_t i) const { return k * species.size() + i; }
};

// One push, as the C API receives it, with names already copied.
struct Push {
    std::vector<std::string> species;
    std::vector<double> times;
    std::vector<double> values;   // n_points x n_species
    std::vector<double> sigma;    // empty or same shape
    std::vector<uint8_t> missing; // empty or same shape
};

class DataStore {
public:
    // Sets the observed species (before any data). Ids must be distinct.
    Status set_species(const std::vector<std::string>& ids);
    const std::vector<std::string>& species() const { return species_; }

    // Merges a push into a new version (spec section 8): a point at a new time is appended; a point at an
    // existing time replaces the old value of each species the push gives a value for. A missing point gives no
    // value, so it leaves an existing value in place. A time repeated within one push: the later row wins.
    // Every successful push increments the version. A push that fails changes nothing.
    Status push(const Push& p);

    std::shared_ptr<const DataSet> current() const { return current_; }
    int64_t version() const { return current_ ? current_->version : 0; }

private:
    std::vector<std::string> species_;
    std::shared_ptr<const DataSet> current_;
};

// What fitness needs from a data version, computed once per version: sigma filled in with the default,
// each observed species' model index, and the number M of non-missing points.
struct FitnessData {
    std::shared_ptr<const DataSet> data;
    std::vector<double> sigma;    // per point; default rel_sigma x max_k |d_ik| where the data gave none
    size_t n_points = 0;          // M
    double t0 = 0;                // simulation start: the first data time
    std::vector<double> times;    // data times
    std::vector<double> first;    // per observed species: value at the first data time (0 if negative), NaN if missing
};
FitnessData prepare_fitness(std::shared_ptr<const DataSet> data, double rel_sigma);

struct FitnessOptions {
    SimOptions sim;
    bool observed_from_data = true;  // init.observed_from_data
    // fitness.horizon (not in the spec): the model must also simulate this far past the last data time, or F is
    // +inf. Nothing past the data is scored; this keeps out models that fit but fail in a forecast.
    double horizon = 0;
};

// Fitness F (spec section 7): mean squared normalized residual over the non-missing points, +inf when the
// simulation fails or the model lacks an observed species. With observed_from_data, each observed species
// starts at its value at the first data time (the model's own initial value if that point is missing).
// `scratch` is reused between calls to avoid allocation.
// Work statistics of simulations (not used by the algorithm; reported by runs and evolve_trial).
struct SimStats {
    long simulations = 0;     // simulations run
    long steps = 0;           // CVODE steps they took in all
    long long rhs_evals = 0;  // and right-hand-side evaluations
    long max_ok_rhs = 0;      // most right-hand-side evaluations one successful simulation took
    long failed_work = 0;     // simulations that failed on integrator.max_steps or max_rhs_evals
    void add(const SimStats& o) {
        simulations += o.simulations;
        steps += o.steps;
        rhs_evals += o.rhs_evals;
        max_ok_rhs = max_ok_rhs > o.max_ok_rhs ? max_ok_rhs : o.max_ok_rhs;
        failed_work += o.failed_work;
    }
};
struct FitnessScratch {
    std::vector<double> y0, out, times;
    std::vector<int> index;
    SimStats stats;  // of the simulations run with this scratch
};
// With a finite `bound`, the simulation stops as soon as the residuals summed so far already give F > bound, and the
// partial F (a lower bound on F, itself > bound) is returned: the model is known to be worse than the bound.
double fitness(const Model& m, const FitnessData& fd, Integrator& integ, const FitnessOptions& opt,
               FitnessScratch& scratch, double bound = std::numeric_limits<double>::infinity());

// Writes the initial values fitness simulates with into the model: with observed_from_data, each observed species
// that has a value at the first data time gets that value as its initial value (fitness ignores the model's own
// value there). Run results pass through this, so an exported member starts where the fitted trajectory started and
// reproduces it (spec section 12). Fitness is unchanged.
void apply_data_initials(Model& m, const FitnessData& fd, const FitnessOptions& opt);

// Selection score: F plus the optional size penalty complexity_weight x (number of parameters) / M.
double penalized_fitness(double f, const Model& m, const FitnessData& fd, double complexity_weight);

}  // namespace ensgen
