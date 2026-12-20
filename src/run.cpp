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
    auto i64 = [&](const char* k) { return std::get<int64_t>(get(k, KeyType::Int)); };
    auto dbl = [&](const char* k) { return std::get<double>(get(k, KeyType::Double)); };
    RunSettings s;
    s.population = static_cast<int>(i64("population.size"));
    s.max_generations = static_cast<long>(i64("run.max_generations"));
    s.max_rhs_evals = static_cast<long long>(i64("run.max_rhs_evals"));
    s.threshold = dbl("fitness.threshold");
    s.survival_fraction = dbl("selection.survival_fraction");
    s.elites = static_cast<int>(i64("selection.elites_per_niche"));
    s.complexity_weight = dbl("fitness.complexity_weight");
    s.early_stop = std::get<bool>(get("fitness.early_stop", KeyType::Bool));
    s.distance_threshold = dbl("speciation.distance_threshold");
    s.stagnation_generations = static_cast<int>(i64("speciation.stagnation_generations"));
    s.target_niches = static_cast<int>(i64("speciation.target_niches"));
    s.threshold_step = dbl("speciation.threshold_step");
    s.reduce = std::get<bool>(get("run.reduce", KeyType::Bool));
    s.extra_generations = static_cast<long>(i64("run.extra_generations"));
    s.fitness.sim.rtol = dbl("integrator.rtol");
    s.fitness.sim.atol = dbl("integrator.atol");
    s.fitness.sim.max_steps = static_cast<long>(i64("integrator.max_steps"));
    s.fitness.sim.max_rhs_evals = static_cast<long>(i64("integrator.max_rhs_evals"));
    s.fitness.observed_from_data = std::get<bool>(get("init.observed_from_data", KeyType::Bool));
    s.fitness.horizon = std::get<double>(get("fitness.horizon", KeyType::Double));
    return s;
}

void assign_niches(std::vector<Niche>& niches, const std::vector<std::vector<std::string>>& sigs, double threshold,
                   int& next_id) {
    for (auto& n : niches) n.members.clear();
    for (size_t i = 0; i < sigs.size(); ++i) {
        bool placed = false;
        for (auto& n : niches)
            if (signature_distance(n.representative, sigs[i]) <= threshold) {
                n.members.push_back(i);
                placed = true;
                break;
            }
        if (!placed) {
            Niche n;
            n.id = next_id++;
            n.representative = sigs[i];
            n.members.push_back(i);
            niches.push_back(std::move(n));
        }
    }
    niches.erase(std::remove_if(niches.begin(), niches.end(), [](const Niche& n) { return n.members.empty(); }),
                 niches.end());
}

size_t update_stagnation(std::vector<Niche>& niches, const std::vector<double>& f, int limit, size_t best) {
    size_t removed = 0;
    for (auto& n : niches) {
        double nb = std::numeric_limits<double>::infinity();
        bool has_best = false;
        for (size_t i : n.members) {
            nb = std::min(nb, f[i]);
            has_best = has_best || i == best;
        }
        if (nb < n.best) {
            n.best = nb;
            n.stagnant = 0;
        } else {
            ++n.stagnant;
        }
        bool was = n.removed;
        n.removed = n.stagnant >= limit && !has_best;
        if (n.removed && !was) ++removed;
    }
    return removed;
}

std::vector<size_t> allocate_offspring(const std::vector<Niche>& niches, const std::vector<double>& f, size_t n,
                                       double scale) {
    const size_t k = niches.size();
    std::vector<double> w(k, 0.0);
    double total = 0;
    size_t live = 0;
    for (size_t j = 0; j < k; ++j) {
        if (niches[j].removed) continue;
        ++live;
        double sum = 0;
        for (size_t i : niches[j].members) sum += std::isfinite(f[i]) ? 1.0 / (1.0 + f[i] / scale) : 0.0;
        w[j] = sum / static_cast<double>(niches[j].members.size());
        total += w[j];
    }
    std::vector<size_t> count(k, 0);
    if (live == 0) return count;
    if (!(total > 0)) {  // every model failed: share equally
        for (size_t j = 0; j < k; ++j)
            if (!niches[j].removed) w[j] = 1;
        total = static_cast<double>(live);
    }
    // Largest remainders; ties go to the earlier niche, so the result is deterministic.
    std::vector<std::pair<double, size_t>> rem;
    size_t given = 0;
    for (size_t j = 0; j < k; ++j) {
        double exact = static_cast<double>(n) * w[j] / total;
        count[j] = static_cast<size_t>(std::floor(exact));
        given += count[j];
        if (!niches[j].removed) rem.push_back({exact - std::floor(exact), j});
    }
    std::stable_sort(rem.begin(), rem.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    for (size_t r = 0; given < n; ++r, ++given) ++count[rem[r % rem.size()].second];
    return count;
}

int reduce_model(Model& m, double& f, const MutationContext& ctx, const FitnessData& data, Integrator& integ,
                 const FitnessOptions& opt, double threshold) {
    FitnessScratch scratch;
    int removals = 0;
    for (;;) {
        const int floating = ctx.settings().require_connected ? unanchored_species(m) : 0;
        Model best_model;
        double best_f = std::numeric_limits<double>::infinity();
        auto consider = [&](Model c) {
            c.rebuild();
            if (ctx.settings().require_connected && unanchored_species(c) > floating) return;
            const double fc = fitness(c, data, integ, opt, scratch, threshold);
            if (fc < threshold && fc < best_f) {
                best_f = fc;
                best_model = std::move(c);
            }
        };
        for (size_t j = 0; j < m.reactions.size(); ++j) {
            Model c = m;
            c.remove_reaction(static_cast<int>(j));
            consider(std::move(c));
            for (size_t k = 0; k < m.reactions[j].multipliers.size(); ++k) {
                Model d = m;
                d.remove_multiplier(static_cast<int>(j), static_cast<int>(k));
                consider(std::move(d));
            }
        }
        if (!(best_f < threshold)) return removals;
        m = std::move(best_model);
        f = best_f;
        ++removals;
    }
}

void run_eval_task(EvalTask& t, Integrator& integ, FitnessScratch& scratch) {
    scratch.stats = SimStats{};
    t.f = fitness(*t.model, *t.data, integ, *t.options, scratch, t.bound);
    t.stats = scratch.stats;
}

RunResult run_single(const MutationContext& ctx, const FitnessData& data, const RunSettings& st, Rng& rng,
                     Integrator& integ, const std::vector<Model>& seeds,
                     const std::function<void(const GenerationInfo&)>& on_generation) {
    FitnessScratch scratch;
    const Evaluator serial = [&](std::vector<EvalTask>& tasks) {
        for (auto& t : tasks) run_eval_task(t, integ, scratch);
    };
    return run_single(ctx, data, st, rng, integ, serial, seeds, on_generation);
}

RunResult run_single(const MutationContext& ctx, const FitnessData& data, const RunSettings& st, Rng& rng,
                     Integrator& integ, const Evaluator& evaluate_batch, const std::vector<Model>& seeds,
                     const std::function<void(const GenerationInfo&)>& on_generation) {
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

    RunResult res;
    SimStats stats;
    const FitnessData* fd = &data;
    std::vector<double> f(n), score(n);
    std::vector<std::vector<std::string>> sigs(n);
    // Evaluates the models at `idx` as one batch; results are written back by index.
    auto evaluate = [&](const std::vector<size_t>& idx, double bound) {
        std::vector<EvalTask> tasks(idx.size());
        for (size_t k = 0; k < idx.size(); ++k) {
            tasks[k].model = &pop[idx[k]];
            tasks[k].data = fd;
            tasks[k].options = &st.fitness;
            tasks[k].bound = bound;
        }
        evaluate_batch(tasks);
        for (size_t k = 0; k < idx.size(); ++k) {
            const size_t i = idx[k];
            f[i] = tasks[k].f;
            score[i] = penalized_fitness(f[i], pop[i], *fd, st.complexity_weight);
            sigs[i] = signature(pop[i]);
            stats.add(tasks[k].stats);
        }
    };
    std::vector<size_t> all(n);
    std::iota(all.begin(), all.end(), size_t{0});
    evaluate(all, std::numeric_limits<double>::infinity());

    std::vector<Niche> niches;
    int next_niche = 0;
    double distance = st.distance_threshold;
    long first_below = -1;  // generation in which the best model first fell below the threshold
    for (long gen = 0;; ++gen) {
        if (st.data_at) {  // new data: re-evaluate the whole population before going on (spec section 8)
            const FitnessData* nd = st.data_at(gen);
            if (nd && nd != fd) {
                fd = nd;
                evaluate(all, std::numeric_limits<double>::infinity());
                ++res.data_switches;
            }
        }
        size_t best = 0;
        for (size_t i = 1; i < n; ++i)
            if (f[i] < f[best]) best = i;

        // Speciate (or, without speciation, one niche that never stagnates).
        size_t removed = 0;
        if (st.speciation) {
            assign_niches(niches, sigs, distance, next_niche);
            removed = update_stagnation(niches, f, st.stagnation_generations, best);
        } else {
            niches.assign(1, Niche{});
            niches[0].members.resize(n);
            std::iota(niches[0].members.begin(), niches[0].members.end(), size_t{0});
        }
        size_t live = 0;
        for (const auto& nc : niches) live += nc.removed ? 0 : 1;
        if (on_generation)
            on_generation(GenerationInfo{gen, f[best], live, removed, distance, stats.simulations, stats.steps,
                                         stats.rhs_evals});
        // Adaptive threshold (not in the spec): steer the niche count toward the target for the next generation.
        if (st.speciation && st.target_niches > 0) {
            const size_t target = static_cast<size_t>(st.target_niches);
            if (niches.size() > target) distance += st.threshold_step;
            else if (niches.size() < target) distance -= st.threshold_step;
            distance = std::min(std::max(distance, st.threshold_step), 2.0);
        }

        const bool over_budget = st.max_rhs_evals > 0 && stats.rhs_evals > st.max_rhs_evals;
        const bool stopped = st.stop && st.stop->load(std::memory_order_relaxed);
        if (f[best] < st.threshold && first_below < 0) first_below = gen;
        // New data can lift the best model back above the threshold; the extra generations then start again.
        if (!(f[best] < st.threshold)) first_below = -1;
        const bool done = first_below >= 0 && gen - first_below >= st.extra_generations;
        if (done || gen >= st.max_generations || over_budget || stopped) {
            // Converged: of the models below the threshold, the member is the one selection prefers (lowest
            // penalized score), so with a size penalty the simplest model that fits wins. Without a penalty
            // that is the model with the lowest F.
            size_t member = best;
            if (f[best] < st.threshold)
                for (size_t i = 0; i < n; ++i)
                    if (f[i] < st.threshold && score[i] < score[member]) member = i;
            res.best = pop[member];
            res.fitness = f[member];
            res.generations = gen;
            res.converged = f[best] < st.threshold;
            res.work_limit = !res.converged && over_budget;
            res.stopped = !res.converged && !over_budget && stopped && gen < st.max_generations;
            res.simulations = stats.simulations;
            res.sim_steps = stats.steps;
            res.rhs_evals = stats.rhs_evals;
            res.max_ok_rhs = stats.max_ok_rhs;
            res.failed_work = stats.failed_work;
            if (res.converged && st.reduce && !stopped) {
                res.reactions_before_reduce = res.best.reactions.size();
                reduce_model(res.best, res.fitness, ctx, *fd, integ, st.fitness, st.threshold);
            }
            apply_data_initials(res.best, *fd, st.fitness);
            res.data = fd;
            return res;
        }

        // Reproduce niche by niche. Selection inside a niche uses the penalized score; ties keep population order.
        const std::vector<size_t> share = allocate_offspring(niches, f, n, st.threshold);
        std::vector<Model> next;
        std::vector<double> nf, ns;
        std::vector<std::vector<std::string>> nsig;
        std::vector<bool> fresh;  // needs evaluation
        next.reserve(n);
        bool best_kept = false;
        auto keep = [&](size_t i) {
            next.push_back(pop[i]);
            nf.push_back(f[i]);
            ns.push_back(score[i]);
            nsig.push_back(sigs[i]);
            fresh.push_back(false);
            best_kept = best_kept || i == best;
        };
        for (size_t j = 0; j < niches.size(); ++j) {
            if (share[j] == 0) continue;
            std::vector<size_t> members = niches[j].members;
            std::stable_sort(members.begin(), members.end(), [&](size_t a, size_t b) { return score[a] < score[b]; });
            const size_t parents = std::min(members.size(), std::max<size_t>(
                1, static_cast<size_t>(std::ceil(st.survival_fraction * static_cast<double>(members.size())))));
            const size_t elites = std::min({static_cast<size_t>(std::max(st.elites, 0)), share[j], members.size()});
            for (size_t e = 0; e < elites; ++e) keep(members[e]);
            for (size_t c = elites; c < share[j]; ++c) {
                Model child = pop[members[static_cast<size_t>(rng.index(parents))]];
                mutate(child, ctx, rng);
                next.push_back(std::move(child));
                nf.push_back(0);
                ns.push_back(0);
                nsig.emplace_back();
                fresh.push_back(true);
            }
        }
        if (!best_kept) {  // the run's best model always survives: it replaces the last child
            next.back() = pop[best];
            nf.back() = f[best];
            ns.back() = score[best];
            nsig.back() = sigs[best];
            fresh.back() = false;
        }
        // Early stop: a child whose F already exceeds the F at the parent cut (the survival_fraction quantile of
        // this generation) is worse than the models kept as parents; its simulation stops there and its F is the
        // partial sum, a lower bound that is still above the cut.
        double bound = std::numeric_limits<double>::infinity();
        if (st.early_stop) {
            std::vector<double> sorted(f.begin(), f.end());
            std::sort(sorted.begin(), sorted.end());
            const size_t q = std::min(n - 1, static_cast<size_t>(std::ceil(st.survival_fraction * static_cast<double>(n))));
            bound = sorted[q];
        }
        pop = std::move(next);
        f = std::move(nf);
        score = std::move(ns);
        sigs = std::move(nsig);
        std::vector<size_t> todo;
        for (size_t i = 0; i < n; ++i)
            if (fresh[i]) todo.push_back(i);
        evaluate(todo, bound);
    }
}

}  // namespace ensgen
