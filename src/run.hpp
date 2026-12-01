// One evolutionary run (spec section 7): speciated population, mutation only, optional Levenberg-Marquardt.
#pragma once

#include "config.hpp"
#include "data.hpp"
#include "engine.hpp"
#include "model.hpp"
#include "mutate.hpp"
#include "rng.hpp"

#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace ensgen {

struct RunSettings {
    int population = 100;              // population.size
    long max_generations = 2000;       // run.max_generations
    double threshold = 1.0;            // fitness.threshold
    double survival_fraction = 0.3;    // selection.survival_fraction
    int elites = 1;                    // selection.elites_per_niche
    double complexity_weight = 0;      // fitness.complexity_weight
    bool speciation = true;            // off: one niche, plain truncation selection (M5)
    double distance_threshold = 0.7;   // speciation.distance_threshold (0 to 2)
    int stagnation_generations = 50;   // speciation.stagnation_generations
    bool lm = false;                   // lm.enabled
    int lm_iterations = 10;            // lm.max_iterations
    FitnessOptions fitness;            // integrator settings, init.observed_from_data
};
RunSettings run_settings(const Config& c);

struct RunResult {
    Model best;
    double fitness = 0;      // unpenalized F of the best model
    long generations = 0;    // reproduction rounds done
    bool converged = false;  // best F < threshold
    long lm_calls = 0;       // Levenberg-Marquardt calibrations run
};

struct GenerationInfo {
    long generation;
    double best;         // best unpenalized F
    size_t niches;       // niches after speciation (removed stagnant niches not counted)
    size_t removed;      // niches removed for stagnation this generation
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
// niche's mean of 1/(1 + F) (largest remainders). Returns one count per niche.
std::vector<size_t> allocate_offspring(const std::vector<Niche>& niches, const std::vector<double>& f, size_t n);

// Levenberg-Marquardt on the log parameters with a finite-difference Jacobian of the residuals, up to
// `iterations` steps, staying within the parameter bounds. Keeps the result only if F improves. Returns the
// number of accepted steps.
int calibrate(Model& m, const FitnessData& fd, Integrator& integ, const FitnessOptions& opt, int iterations,
              FitnessScratch& scratch);

// Runs from a random population (seeds empty) or from seed models: each seed once, then mutants of the seeds in
// turn. Every generation: evaluate, stop when the best F is below the threshold or the generation limit is
// reached, speciate, allocate offspring to niches, keep each niche's best survival_fraction as parents and its
// best `elites` unchanged (the run's best model always survives), and fill each niche's share with copies of
// random parents, each given one mutation event (then LM after a structural one, if enabled).
RunResult run_single(const MutationContext& ctx, const FitnessData& data, const RunSettings& settings, Rng& rng,
                     Integrator& integ, const std::vector<Model>& seeds = {},
                     const std::function<void(const GenerationInfo&)>& on_generation = {});

}  // namespace ensgen
