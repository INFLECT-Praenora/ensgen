// One evolutionary run (spec section 7): speciated population, mutation only.
#pragma once

#include "config.hpp"
#include "data.hpp"
#include "engine.hpp"
#include "model.hpp"
#include "mutate.hpp"
#include "rng.hpp"

#include <atomic>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace ensgen {

struct RunSettings {
    int population = 50;               // population.size
    long max_generations = 10000;      // run.max_generations
    // run.max_rhs_evals (not in the spec): a run whose simulations have evaluated the right-hand side more often than
    // this in all is abandoned like one at run.max_generations. A count of work, not a time, so runs stay
    // deterministic. 0: no limit.
    long long max_rhs_evals = 0;
    double threshold = 1.0;            // fitness.threshold
    double survival_fraction = 0.3;    // selection.survival_fraction
    int elites = 1;                    // selection.elites_per_niche
    double complexity_weight = 0.01;   // fitness.complexity_weight
    bool early_stop = false;           // fitness.early_stop: stop simulating a child once it is worse than the parents
    bool speciation = true;            // off: one niche, plain truncation selection (M5)
    double distance_threshold = 1.0;   // speciation.distance_threshold (0 to 2)
    int stagnation_generations = 50;   // speciation.stagnation_generations
    // speciation.target_niches: above 0, the distance threshold adapts each generation (starting from
    // distance_threshold) by +-threshold_step, within [threshold_step, 2], toward this many niches. 0: fixed.
    int target_niches = 10;
    double threshold_step = 0.05;      // speciation.threshold_step
    bool reduce = false;               // run.reduce: prune the converged member (reduce_model) before returning it
    // run.extra_generations (not in the spec): once the best model first falls below the threshold, the run goes on
    // for this many more generations before it picks its member, so the member need not be a model that only just
    // fits. 0: stop at the first generation below the threshold.
    long extra_generations = 0;
    FitnessOptions fitness;            // integrator settings, init.observed_from_data
    // Set by another thread to stop the run at its next generation boundary (ens_stop). Not owned.
    const std::atomic<bool>* stop = nullptr;
    // Streaming data (spec section 8): called at each generation boundary with the generations done so far; returns
    // the data the run should fit from then on. A different pointer than the run's current data makes the run
    // re-evaluate its whole population against it before continuing. Empty: the data never changes.
    std::function<const FitnessData*(long generation)> data_at;
};
RunSettings run_settings(const Config& c);

struct RunResult {
    Model best;
    double fitness = 0;      // unpenalized F of the best model
    long generations = 0;    // reproduction rounds done
    bool converged = false;  // best F < threshold
    size_t reactions_before_reduce = 0;  // reactions of the member before run.reduce pruned it (0: not reduced)
    long simulations = 0;    // fitness simulations the run did (run.reduce's not counted)
    long sim_steps = 0;      // CVODE steps they took in all
    long long rhs_evals = 0; // and right-hand-side evaluations
    long max_ok_rhs = 0;     // most right-hand-side evaluations one successful simulation took
    long failed_work = 0;    // simulations that failed on integrator.max_steps or integrator.max_rhs_evals
    bool work_limit = false; // abandoned at run.max_rhs_evals
    bool stopped = false;    // stopped through RunSettings::stop
    const FitnessData* data = nullptr;  // the data the result was scored on (changes through RunSettings::data_at)
    int data_switches = 0;              // times the run switched to new data
};

// One fitness evaluation, the unit of work the thread pool runs (spec section 11). Pure: it uses no random numbers
// and writes only its own result, so the order in which tasks run never matters.
struct EvalTask {
    const Model* model = nullptr;
    const FitnessData* data = nullptr;
    const FitnessOptions* options = nullptr;
    double bound = std::numeric_limits<double>::infinity();  // early stop (fitness)
    double f = 0;      // result: unpenalized F
    SimStats stats;    // result: work done
};
// Runs a task with a worker's own integrator and scratch space.
void run_eval_task(EvalTask& t, Integrator& integ, FitnessScratch& scratch);
// Evaluates a batch of tasks (all of one generation of one run) and returns when every one has its result.
using Evaluator = std::function<void(std::vector<EvalTask>&)>;

// Model reduction (not in the spec; ModelEvolver prunes the same way): repeatedly removes the one reaction or
// regulator whose removal gives the lowest F, as long as F stays below `threshold` and no subnetwork is cut off
// from the observed species (when ctx.settings().require_connected); parameters are not refitted. Stops when no
// removal qualifies. Returns the number of removals; `f` is updated to the reduced model's F.
int reduce_model(Model& m, double& f, const MutationContext& ctx, const FitnessData& data, Integrator& integ,
                 const FitnessOptions& opt, double threshold);

struct GenerationInfo {
    long generation;
    double best;         // best unpenalized F
    size_t niches;       // niches after speciation (removed stagnant niches not counted)
    size_t removed;      // niches removed for stagnation this generation
    double distance_threshold;  // threshold used for this generation's speciation
    long simulations;    // fitness simulations so far in this run
    long sim_steps;      // CVODE steps they took in all
    long long rhs_evals; // and right-hand-side evaluations
};

// A niche of a speciated population.
struct Niche {
    int id = 0;
    std::vector<std::string> representative;  // signature of the model that founded it, carried over
    double best = std::numeric_limits<double>::infinity();  // best F seen in it
    int stagnant = 0;                          // generations without improvement
    std::vector<size_t> members;               // population indices this generation
    bool removed = false;                      // stagnant: gets no offspring
};

// Speciation step 3: each model joins the first niche whose representative is within `threshold` (distance
// <= threshold), else founds a new niche with itself as representative. Niches left empty are dropped.
// The distance of spec section 7 runs from 0 (same structure) to 2 (no reaction in common).
void assign_niches(std::vector<Niche>& niches, const std::vector<std::vector<std::string>>& signatures,
                   double threshold, int& next_id);

// Stagnation (step 4): a niche whose best F didn't improve this generation counts one more stagnant generation;
// at `limit` it is removed, unless it holds the run's best model (index `best`). Returns how many were removed.
size_t update_stagnation(std::vector<Niche>& niches, const std::vector<double>& f, int limit, size_t best);

// Offspring allocation (step 4): n slots shared among the niches that aren't removed, in proportion to each
// niche's mean of 1/(1 + F/scale) (largest remainders). Returns one count per niche. Runs pass
// fitness.threshold as the scale, so F is measured against what counts as usable; at the default threshold 1 this
// is the spec's 1/(1 + F).
std::vector<size_t> allocate_offspring(const std::vector<Niche>& niches, const std::vector<double>& f, size_t n,
                                       double scale = 1.0);

// Runs from a random population (seeds empty) or from seed models: each seed once, then mutants of the seeds in
// turn. Every generation: evaluate, stop when the best F is below the threshold or the generation limit is
// reached, speciate, allocate offspring to niches, keep each niche's best survival_fraction as parents and its
// best `elites` unchanged (the run's best model always survives), and fill each niche's share with copies of
// random parents, each given one mutation event.
// Evaluations run one after another on `integ`.
RunResult run_single(const MutationContext& ctx, const FitnessData& data, const RunSettings& settings, Rng& rng,
                     Integrator& integ, const std::vector<Model>& seeds = {},
                     const std::function<void(const GenerationInfo&)>& on_generation = {});
// Each generation's evaluations go to `evaluate` as one batch (the ensemble's thread pool). `integ` is still used
// for run.reduce, on the calling thread.
RunResult run_single(const MutationContext& ctx, const FitnessData& data, const RunSettings& settings, Rng& rng,
                     Integrator& integ, const Evaluator& evaluate, const std::vector<Model>& seeds,
                     const std::function<void(const GenerationInfo&)>& on_generation = {});

}  // namespace ensgen
