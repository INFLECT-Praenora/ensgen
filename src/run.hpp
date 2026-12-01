// One evolutionary run (spec section 7). M5: truncation selection without speciation.
#pragma once

#include "config.hpp"
#include "data.hpp"
#include "engine.hpp"
#include "model.hpp"
#include "mutate.hpp"
#include "rng.hpp"

#include <functional>
#include <vector>

namespace ensgen {

struct RunSettings {
    int population = 100;             // population.size
    long max_generations = 2000;      // run.max_generations
    double threshold = 1.0;           // fitness.threshold
    double survival_fraction = 0.3;   // selection.survival_fraction
    int elites = 1;                   // selection.elites_per_niche
    double complexity_weight = 0;     // fitness.complexity_weight
    FitnessOptions fitness;           // integrator settings, init.observed_from_data
};
RunSettings run_settings(const Config& c);

struct RunResult {
    Model best;
    double fitness = 0;     // unpenalized F of the best model
    long generations = 0;   // reproduction rounds done
    bool converged = false; // best F < threshold
};

// Runs from a random population (seeds empty) or from seed models: each seed once, then mutants of the seeds in
// turn. Every generation: evaluate, stop if the best F is below the threshold or the generation limit is reached,
// keep the best survival_fraction as parents, copy the best `elites` unchanged (at least the best model), and
// fill the population with copies of random parents, each given one mutation event.
// `on_generation`, if given, is called after each evaluation with the generation and best F.
RunResult run_single(const MutationContext& ctx, const FitnessData& data, const RunSettings& settings, Rng& rng,
                     Integrator& integ, const std::vector<Model>& seeds = {},
                     const std::function<void(long, double)>& on_generation = {});

}  // namespace ensgen
