#include "run.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace ensgen {

RunSettings run_settings(const Config& c) {
    auto get = [&](const char* k, KeyType t) {
        Value v;
        c.get(k, t, v);
        return v;
    };
    RunSettings s;
    s.population = static_cast<int>(std::get<int64_t>(get("population.size", KeyType::Int)));
    s.max_generations = static_cast<long>(std::get<int64_t>(get("run.max_generations", KeyType::Int)));
    s.threshold = std::get<double>(get("fitness.threshold", KeyType::Double));
    s.survival_fraction = std::get<double>(get("selection.survival_fraction", KeyType::Double));
    s.elites = static_cast<int>(std::get<int64_t>(get("selection.elites_per_niche", KeyType::Int)));
    s.complexity_weight = std::get<double>(get("fitness.complexity_weight", KeyType::Double));
    s.fitness.sim.rtol = std::get<double>(get("integrator.rtol", KeyType::Double));
    s.fitness.sim.atol = std::get<double>(get("integrator.atol", KeyType::Double));
    s.fitness.sim.max_steps = static_cast<long>(std::get<int64_t>(get("integrator.max_steps", KeyType::Int)));
    s.fitness.observed_from_data = std::get<bool>(get("init.observed_from_data", KeyType::Bool));
    return s;
}

RunResult run_single(const MutationContext& ctx, const FitnessData& data, const RunSettings& st, Rng& rng,
                     Integrator& integ, const std::vector<Model>& seeds,
                     const std::function<void(long, double)>& on_generation) {
    const size_t n = static_cast<size_t>(std::max(st.population, 2));
    std::vector<Model> pop;
    pop.reserve(n);
    if (seeds.empty()) {
        while (pop.size() < n) pop.push_back(random_model(ctx, rng));
    } else {
        for (const auto& s : seeds)
            if (pop.size() < n) pop.push_back(s);
        for (size_t k = 0; pop.size() < n; ++k) {
            Model m = seeds[k % seeds.size()];
            mutate(m, ctx, rng);
            pop.push_back(std::move(m));
        }
    }

    FitnessScratch scratch;
    std::vector<double> f(n), score(n);
    auto evaluate = [&](size_t i) {
        f[i] = fitness(pop[i], data, integ, st.fitness, scratch);
        score[i] = penalized_fitness(f[i], pop[i], data, st.complexity_weight);
    };
    for (size_t i = 0; i < n; ++i) evaluate(i);

    RunResult res;
    std::vector<size_t> order(n);
    for (long gen = 0;; ++gen) {
        std::iota(order.begin(), order.end(), size_t{0});
        // Selection uses the penalized score; ties keep population order, so the sort is deterministic.
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return score[a] < score[b]; });
        // The run's best model is judged on the unpenalized F.
        size_t best = order[0];
        for (size_t i : order)
            if (f[i] < f[best]) best = i;
        if (on_generation) on_generation(gen, f[best]);
        if (f[best] < st.threshold || gen >= st.max_generations) {
            res.best = pop[best];
            res.fitness = f[best];
            res.generations = gen;
            res.converged = f[best] < st.threshold;
            return res;
        }

        const size_t parents = std::max<size_t>(1, static_cast<size_t>(std::ceil(st.survival_fraction * static_cast<double>(n))));
        const size_t elites = std::min<size_t>(static_cast<size_t>(std::max(st.elites, 0)), parents);
        std::vector<Model> next;
        std::vector<double> nf, ns;
        next.reserve(n);
        // The run's best model always survives unchanged, then the elites by score.
        next.push_back(pop[best]);
        nf.push_back(f[best]);
        ns.push_back(score[best]);
        for (size_t k = 0; k < elites && next.size() < n; ++k)
            if (order[k] != best) {
                next.push_back(pop[order[k]]);
                nf.push_back(f[order[k]]);
                ns.push_back(score[order[k]]);
            }
        const size_t kept = next.size();
        while (next.size() < n) {
            Model child = pop[order[static_cast<size_t>(rng.index(parents))]];
            mutate(child, ctx, rng);
            next.push_back(std::move(child));
            nf.push_back(0);
            ns.push_back(0);
        }
        pop = std::move(next);
        f = std::move(nf);
        score = std::move(ns);
        for (size_t i = kept; i < n; ++i) evaluate(i);
    }
}

}  // namespace ensgen
