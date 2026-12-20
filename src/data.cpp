#include "data.hpp"

#include "ensgen.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <set>

namespace ensgen {

Status DataStore::set_species(const std::vector<std::string>& ids) {
    if (ids.empty()) return Status::Error(ENS_ERR_ARG, "at least one observed species is needed");
    std::set<std::string> seen;
    for (const auto& id : ids) {
        if (id.empty()) return Status::Error(ENS_ERR_ARG, "observed species id is empty");
        if (!seen.insert(id).second) return Status::Error(ENS_ERR_ARG, "observed species '" + id + "' is listed twice");
    }
    if (current_) return Status::Error(ENS_ERR_STATE, "observed species can't change after data has been pushed");
    species_ = ids;
    return Status::Ok();
}

Status DataStore::push(const Push& p) {
    const size_t ns = p.species.size(), np = p.times.size();
    if (species_.empty()) return Status::Error(ENS_ERR_STATE, "set the observed species before pushing data");
    if (ns == 0) return Status::Error(ENS_ERR_ARG, "push has no species");
    if (np == 0) return Status::Error(ENS_ERR_ARG, "push has no time points");
    if (p.values.size() != np * ns)
        return Status::Error(ENS_ERR_ARG, "values has " + std::to_string(p.values.size()) + " entries, expected " +
                                              std::to_string(np) + " points x " + std::to_string(ns) + " species");
    if (!p.sigma.empty() && p.sigma.size() != np * ns)
        return Status::Error(ENS_ERR_ARG, "sigma must have the same shape as values");
    if (!p.missing.empty() && p.missing.size() != np * ns)
        return Status::Error(ENS_ERR_ARG, "missing must have the same shape as values");

    std::vector<size_t> col(ns);
    std::set<std::string> seen;
    for (size_t i = 0; i < ns; ++i) {
        auto it = std::find(species_.begin(), species_.end(), p.species[i]);
        if (it == species_.end())
            return Status::Error(ENS_ERR_ARG, "unknown species '" + p.species[i] + "' (not an observed species)");
        if (!seen.insert(p.species[i]).second)
            return Status::Error(ENS_ERR_ARG, "species '" + p.species[i] + "' appears twice in the push");
        col[i] = static_cast<size_t>(it - species_.begin());
    }
    for (size_t k = 0; k < np; ++k) {
        if (!std::isfinite(p.times[k]))
            return Status::Error(ENS_ERR_ARG, "time point " + std::to_string(k) + " is not finite");
        for (size_t i = 0; i < ns; ++i) {
            size_t a = k * ns + i;
            if (!p.missing.empty() && p.missing[a]) continue;
            if (!std::isfinite(p.values[a]))
                return Status::Error(ENS_ERR_ARG, "value of '" + p.species[i] + "' at time " + std::to_string(p.times[k]) +
                                                      " is not finite (mark it missing instead)");
            if (!p.sigma.empty() && !(p.sigma[a] > 0 && std::isfinite(p.sigma[a])))
                return Status::Error(ENS_ERR_ARG, "sigma of '" + p.species[i] + "' at time " + std::to_string(p.times[k]) +
                                                      " must be positive and finite");
        }
    }

    // Merge into rows keyed by time.
    struct Row {
        std::vector<double> value, sigma;
        std::vector<uint8_t> missing;
    };
    const size_t n = species_.size();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::map<double, Row> rows;
    if (current_) {
        const DataSet& d = *current_;
        for (size_t k = 0; k < d.n_times(); ++k) {
            Row& r = rows[d.times[k]];
            r.value.assign(d.values.begin() + static_cast<std::ptrdiff_t>(d.at(k, 0)),
                           d.values.begin() + static_cast<std::ptrdiff_t>(d.at(k, 0) + n));
            r.sigma.assign(d.sigma.begin() + static_cast<std::ptrdiff_t>(d.at(k, 0)),
                           d.sigma.begin() + static_cast<std::ptrdiff_t>(d.at(k, 0) + n));
            r.missing.assign(d.missing.begin() + static_cast<std::ptrdiff_t>(d.at(k, 0)),
                             d.missing.begin() + static_cast<std::ptrdiff_t>(d.at(k, 0) + n));
        }
    }
    for (size_t k = 0; k < np; ++k) {
        auto [it, inserted] = rows.try_emplace(p.times[k]);
        Row& r = it->second;
        if (inserted) {
            r.value.assign(n, 0.0);
            r.sigma.assign(n, nan);
            r.missing.assign(n, 1);
        }
        for (size_t i = 0; i < ns; ++i) {
            size_t a = k * ns + i;
            if (!p.missing.empty() && p.missing[a]) continue;
            r.value[col[i]] = p.values[a];
            r.sigma[col[i]] = p.sigma.empty() ? nan : p.sigma[a];
            r.missing[col[i]] = 0;
        }
    }

    auto d = std::make_shared<DataSet>();
    d->version = version() + 1;
    d->species = species_;
    for (const auto& [t, r] : rows) {
        d->times.push_back(t);
        d->values.insert(d->values.end(), r.value.begin(), r.value.end());
        d->sigma.insert(d->sigma.end(), r.sigma.begin(), r.sigma.end());
        d->missing.insert(d->missing.end(), r.missing.begin(), r.missing.end());
    }
    current_ = std::move(d);
    return Status::Ok();
}

FitnessData prepare_fitness(std::shared_ptr<const DataSet> data, double rel_sigma) {
    FitnessData fd;
    fd.data = data;
    if (!data || data->n_times() == 0) return fd;
    const DataSet& d = *data;
    const size_t n = d.n_species();
    // Default sigma: rel_sigma x the species' largest |value|; rel_sigma itself if every value is 0.
    std::vector<double> scale(n, 0.0);
    for (size_t k = 0; k < d.n_times(); ++k)
        for (size_t i = 0; i < n; ++i)
            if (!d.missing[d.at(k, i)]) scale[i] = std::max(scale[i], std::fabs(d.values[d.at(k, i)]));
    fd.sigma.resize(d.values.size());
    for (size_t k = 0; k < d.n_times(); ++k)
        for (size_t i = 0; i < n; ++i) {
            size_t a = d.at(k, i);
            fd.sigma[a] = std::isnan(d.sigma[a]) ? rel_sigma * (scale[i] > 0 ? scale[i] : 1.0) : d.sigma[a];
            if (!d.missing[a]) ++fd.n_points;
        }
    fd.t0 = d.times.front();
    fd.times = d.times;
    fd.first.resize(n);
    // A starting concentration can't be negative: noisy measurements of a species near zero can be, and starting
    // there would fail every simulation (found with the M9 harness), so a negative first value starts at 0.
    for (size_t i = 0; i < n; ++i)
        fd.first[i] = d.missing[d.at(0, i)] ? std::numeric_limits<double>::quiet_NaN()
                                            : std::max(0.0, d.values[d.at(0, i)]);
    return fd;
}

namespace {

// Simulates the model at the data times; false if it can't (missing observed species, failed simulation).
// 0: ok, 1: stopped by on_output, 2: failed or an observed species is missing.
int simulate_data(const Model& m, const FitnessData& fd, Integrator& integ, const FitnessOptions& opt,
                  FitnessScratch& s, const std::function<bool(size_t)>& on_output = {}) {
    const DataSet& d = *fd.data;
    const size_t n = d.n_species(), ns = m.species.size();
    s.index.resize(n);
    for (size_t i = 0; i < n; ++i) {
        s.index[i] = m.find_species(d.species[i]);
        if (s.index[i] < 0) return 2;
    }
    s.y0.resize(ns);
    for (size_t j = 0; j < ns; ++j) s.y0[j] = m.species[j].initial;
    if (opt.observed_from_data)
        for (size_t i = 0; i < n; ++i)
            if (!std::isnan(fd.first[i])) s.y0[static_cast<size_t>(s.index[i])] = fd.first[i];
    const std::vector<double>* times = &fd.times;
    if (opt.horizon > 0) {
        s.times = fd.times;
        s.times.push_back(fd.times.back() + opt.horizon);
        times = &s.times;
    }
    SimResult r = integ.simulate(m, s.y0, fd.t0, *times, s.out, opt.sim, on_output);
    ++s.stats.simulations;
    s.stats.steps += r.steps;
    s.stats.rhs_evals += r.rhs_evals;
    if (r.ok()) s.stats.max_ok_rhs = std::max(s.stats.max_ok_rhs, r.rhs_evals);
    if (r.status == SimStatus::StepLimit) ++s.stats.failed_work;
    return r.ok() ? 0 : r.status == SimStatus::Stopped ? 1 : 2;
}

}  // namespace

double fitness(const Model& m, const FitnessData& fd, Integrator& integ, const FitnessOptions& opt,
               FitnessScratch& s, double bound) {
    const double inf = std::numeric_limits<double>::infinity();
    if (!fd.data || fd.n_points == 0) return 0.0;
    const DataSet& d = *fd.data;
    const size_t n = d.n_species(), ns = m.species.size();
    const double np = static_cast<double>(fd.n_points);
    double sum = 0;
    auto row = [&](size_t k) {
        if (k >= d.n_times()) return true;  // the fitness.horizon point: it only has to be reached
        for (size_t i = 0; i < n; ++i) {
            size_t a = d.at(k, i);
            if (d.missing[a]) continue;
            double x = (s.out[k * ns + static_cast<size_t>(s.index[i])] - d.values[a]) / fd.sigma[a];
            sum += x * x;
        }
        return !(sum / np > bound);
    };
    const int r = simulate_data(m, fd, integ, opt, s, row);
    if (r == 2) return inf;
    double f = sum / np;
    return std::isfinite(f) ? f : inf;
}

void apply_data_initials(Model& m, const FitnessData& fd, const FitnessOptions& opt) {
    if (!opt.observed_from_data || !fd.data) return;
    const DataSet& d = *fd.data;
    for (size_t i = 0; i < d.n_species() && i < fd.first.size(); ++i) {
        const int j = m.find_species(d.species[i]);
        if (j >= 0 && !std::isnan(fd.first[i])) m.species[static_cast<size_t>(j)].initial = fd.first[i];
    }
}

double penalized_fitness(double f, const Model& m, const FitnessData& fd, double complexity_weight) {
    if (complexity_weight == 0 || fd.n_points == 0) return f;
    return f + complexity_weight * static_cast<double>(m.params.size()) / static_cast<double>(fd.n_points);
}

}  // namespace ensgen
