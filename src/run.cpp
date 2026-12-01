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
    s.threshold = dbl("fitness.threshold");
    s.survival_fraction = dbl("selection.survival_fraction");
    s.elites = static_cast<int>(i64("selection.elites_per_niche"));
    s.complexity_weight = dbl("fitness.complexity_weight");
    s.distance_threshold = dbl("speciation.distance_threshold");
    s.stagnation_generations = static_cast<int>(i64("speciation.stagnation_generations"));
    s.lm = std::get<bool>(get("lm.enabled", KeyType::Bool));
    s.lm_iterations = static_cast<int>(i64("lm.max_iterations"));
    s.fitness.sim.rtol = dbl("integrator.rtol");
    s.fitness.sim.atol = dbl("integrator.atol");
    s.fitness.sim.max_steps = static_cast<long>(i64("integrator.max_steps"));
    s.fitness.observed_from_data = std::get<bool>(get("init.observed_from_data", KeyType::Bool));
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

std::vector<size_t> allocate_offspring(const std::vector<Niche>& niches, const std::vector<double>& f, size_t n) {
    const size_t k = niches.size();
    std::vector<double> w(k, 0.0);
    double total = 0;
    size_t live = 0;
    for (size_t j = 0; j < k; ++j) {
        if (niches[j].removed) continue;
        ++live;
        double sum = 0;
        for (size_t i : niches[j].members) sum += std::isfinite(f[i]) ? 1.0 / (1.0 + f[i]) : 0.0;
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

namespace {

// Solves A x = b (A n x n, row-major) by Gaussian elimination with partial pivoting; false if singular.
bool solve(std::vector<double> a, std::vector<double> b, std::vector<double>& x) {
    const size_t n = b.size();
    for (size_t c = 0; c < n; ++c) {
        size_t p = c;
        for (size_t r = c + 1; r < n; ++r)
            if (std::fabs(a[r * n + c]) > std::fabs(a[p * n + c])) p = r;
        if (!(std::fabs(a[p * n + c]) > 0)) return false;
        if (p != c) {
            for (size_t k = 0; k < n; ++k) std::swap(a[c * n + k], a[p * n + k]);
            std::swap(b[c], b[p]);
        }
        for (size_t r = c + 1; r < n; ++r) {
            double m = a[r * n + c] / a[c * n + c];
            for (size_t k = c; k < n; ++k) a[r * n + k] -= m * a[c * n + k];
            b[r] -= m * b[c];
        }
    }
    x.assign(n, 0.0);
    for (size_t c = n; c-- > 0;) {
        double s = b[c];
        for (size_t k = c + 1; k < n; ++k) s -= a[c * n + k] * x[k];
        x[c] = s / a[c * n + c];
    }
    return true;
}

double cost(const std::vector<double>& r) {
    double s = 0;
    for (double x : r) s += x * x;
    return s;
}

}  // namespace

int calibrate(Model& m, const FitnessData& fd, Integrator& integ, const FitnessOptions& opt, int iterations,
              FitnessScratch& scratch) {
    // Free parameters: those whose bounds leave room to move.
    std::vector<size_t> free;
    for (size_t i = 0; i < m.params.size(); ++i)
        if (m.params[i].upper > m.params[i].lower) free.push_back(i);
    const size_t np = free.size();
    if (np == 0 || iterations <= 0) return 0;
    std::vector<double> r0;
    if (!residuals(m, fd, integ, opt, scratch, r0) || r0.empty()) return 0;
    double c0 = cost(r0);
    const size_t nr = r0.size();
    std::vector<double> lo(np), hi(np);
    for (size_t k = 0; k < np; ++k) {
        lo[k] = std::log(m.params[free[k]].lower);
        hi[k] = std::log(m.params[free[k]].upper);
    }
    double lambda = 1e-3;
    int accepted = 0;
    std::vector<double> J(nr * np), r, A(np * np), g(np), delta;
    for (int it = 0; it < iterations; ++it) {
        // Forward-difference Jacobian in log space.
        for (size_t k = 0; k < np; ++k) {
            double& v = m.param_values[free[k]];
            const double saved = v;
            const double x = std::log(saved);
            const double h = x + 1e-6 <= hi[k] ? 1e-6 : -1e-6;
            v = std::exp(x + h);
            bool ok = residuals(m, fd, integ, opt, scratch, r) && r.size() == nr;
            v = saved;
            for (size_t q = 0; q < nr; ++q) J[q * np + k] = ok ? (r[q] - r0[q]) / h : 0.0;
        }
        std::fill(A.begin(), A.end(), 0.0);
        std::fill(g.begin(), g.end(), 0.0);
        for (size_t q = 0; q < nr; ++q)
            for (size_t a = 0; a < np; ++a) {
                const double ja = J[q * np + a];
                if (ja == 0) continue;
                g[a] += ja * r0[q];
                for (size_t b = 0; b < np; ++b) A[a * np + b] += ja * J[q * np + b];
            }
        bool step_taken = false;
        for (int tries = 0; tries < 10 && !step_taken; ++tries) {
            std::vector<double> M = A, rhs(np);
            for (size_t a = 0; a < np; ++a) {
                M[a * np + a] += lambda * (A[a * np + a] + 1e-12);
                rhs[a] = -g[a];
            }
            if (!solve(M, rhs, delta)) {
                lambda *= 10;
                continue;
            }
            std::vector<double> saved(np);
            for (size_t k = 0; k < np; ++k) {
                double& v = m.param_values[free[k]];
                saved[k] = v;
                v = std::exp(std::min(std::max(std::log(v) + delta[k], lo[k]), hi[k]));
                v = std::min(std::max(v, m.params[free[k]].lower), m.params[free[k]].upper);
            }
            if (residuals(m, fd, integ, opt, scratch, r) && r.size() == nr && cost(r) < c0) {
                r0 = r;
                c0 = cost(r);
                lambda = std::max(lambda / 10, 1e-12);
                step_taken = true;
                ++accepted;
            } else {
                for (size_t k = 0; k < np; ++k) m.param_values[free[k]] = saved[k];
                lambda *= 10;
            }
        }
        if (!step_taken) break;
    }
    return accepted;
}

RunResult run_single(const MutationContext& ctx, const FitnessData& data, const RunSettings& st, Rng& rng,
                     Integrator& integ, const std::vector<Model>& seeds,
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
    FitnessScratch scratch;
    std::vector<double> f(n), score(n);
    std::vector<std::vector<std::string>> sigs(n);
    auto evaluate = [&](size_t i) {
        f[i] = fitness(pop[i], data, integ, st.fitness, scratch);
        score[i] = penalized_fitness(f[i], pop[i], data, st.complexity_weight);
        sigs[i] = signature(pop[i]);
    };
    for (size_t i = 0; i < n; ++i) evaluate(i);

    std::vector<Niche> niches;
    int next_niche = 0;
    for (long gen = 0;; ++gen) {
        size_t best = 0;
        for (size_t i = 1; i < n; ++i)
            if (f[i] < f[best]) best = i;

        // Speciate (or, without speciation, one niche that never stagnates).
        size_t removed = 0;
        if (st.speciation) {
            assign_niches(niches, sigs, st.distance_threshold, next_niche);
            removed = update_stagnation(niches, f, st.stagnation_generations, best);
        } else {
            niches.assign(1, Niche{});
            niches[0].members.resize(n);
            std::iota(niches[0].members.begin(), niches[0].members.end(), size_t{0});
        }
        size_t live = 0;
        for (const auto& nc : niches) live += nc.removed ? 0 : 1;
        if (on_generation) on_generation(GenerationInfo{gen, f[best], live, removed});

        if (f[best] < st.threshold || gen >= st.max_generations) {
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
            return res;
        }

        // Reproduce niche by niche. Selection inside a niche uses the penalized score; ties keep population order.
        const std::vector<size_t> share = allocate_offspring(niches, f, n);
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
                Operator op = mutate(child, ctx, rng);
                if (st.lm && op != Operator::Parameters) {
                    calibrate(child, data, integ, st.fitness, st.lm_iterations, scratch);
                    ++res.lm_calls;
                }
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
        pop = std::move(next);
        f = std::move(nf);
        score = std::move(ns);
        sigs = std::move(nsig);
        for (size_t i = 0; i < n; ++i)
            if (fresh[i]) evaluate(i);
    }
}

}  // namespace ensgen
