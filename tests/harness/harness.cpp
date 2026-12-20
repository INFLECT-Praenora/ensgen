// ensgen_harness (spec section 13, milestone M9): runs one scenario end to end and evaluates the ensemble.
//
//   ensgen_harness SCENARIO [--out DIR] [--repeat N] [--threads N]
//
// Parts (spec section 13):
// - Synthetic data generator: simulates the ground-truth model with EnsGen's engine on the scenario's time grid and
//   adds Gaussian noise with sigma = noise_rel_sigma x the species' largest true value, from noise_seed.
// - Mock upstream: drives EnsGen only through the C API. Pushes follow the scenario's schedule; pushes after the
//   first carry `@gen N`, which become debug.push_at_generation, so the run is reproducible.
// - Evaluator: fitness per member; structural overlap with the ground truth (Jaccard index of the reaction
//   signatures, and of the topology: consumed and produced species only), with hidden species matched up to
//   renaming; forecast calibration on the held-out last points: 80% interval coverage, PIT (rank) histogram and
//   CRPS; timings.
//
// Outputs in DIR (default: the current directory): <scenario>.report.json, <scenario>.trajectories.csv and
// <scenario>.timings.json. Timings are kept out of report.json so that a rerun reproduces report.json byte for byte;
// --repeat N runs the scenario N times and fails unless every report is identical.
//
// The ensemble is driven through the C API alone. The harness links the static library rather than only the shared
// one (as the spec has it) because the generator reuses EnsGen's engine and the evaluator its model parser and
// structural signatures.
//
// Scenario file: `key = value` lines, `#` comments.
//   ground_truth      model file (Antimony as EnsGen exports it; observed species marked by @species ... observed)
//   process_library   library file; may be repeated
//   config            EnsGen config file (optional)
//   <ensgen key>      any key with a dot is an EnsGen configuration key, e.g. ensemble.size = 10
//   t_end, n_points   time grid: n_points evenly spaced times from 0 to t_end (default 20 and 21)
//   noise_rel_sigma   relative noise (default 0.05); noise_seed (default 1)
//   holdout_points    last points never pushed, for the forecast evaluation (default 0)
//   push = a..b [@gen N]   data points a to b (indices into the grid) in one push; the first has no @gen
//   replicates        independent repeats (default 1): repeat k uses noise_seed + k and rng.seed + k; forecast scores
//                     and structural overlap are pooled over the repeats, each repeat is also reported
//   expect_coverage = lo hi   fail unless the pooled 80% interval coverage is within [lo, hi]
//   timeout_s         give up waiting after this many seconds (default: no limit)
#include "ensgen.h"

#include "engine.hpp"
#include "export.hpp"
#include "model.hpp"
#include "rng.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

std::string g_members_dir;   // --members DIR
int g_members_written = 0;   // numbers the files over every replicate and repeat
void write_file(const std::string& path, const std::string& text);

std::string slurp(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot read " + path);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

std::string trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r") - a + 1);
}

std::string dir_of(const std::string& path) {
    const size_t k = path.find_last_of("/\\");
    return k == std::string::npos ? "." : path.substr(0, k);
}

std::string resolve(const std::string& base, const std::string& p) {
    if (p.empty() || p[0] == '/' || p[0] == '\\' || (p.size() > 1 && p[1] == ':')) return p;
    return base + "/" + p;
}

// Shortest text that reads back as the same double, so reports are exact and stable.
std::string num(double v) {
    if (std::isnan(v)) return "null";
    if (std::isinf(v)) return v > 0 ? "1e999" : "-1e999";
    char buf[40];
    for (int p = 6; p <= 17; ++p) {
        std::snprintf(buf, sizeof buf, "%.*g", p, v);
        if (std::strtod(buf, nullptr) == v) break;
    }
    return buf;
}

std::string quote(const std::string& s) {
    std::string o = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') o += '\\';
        if (c == '\n') {
            o += "\\n";
            continue;
        }
        o += c;
    }
    return o + "\"";
}

struct PushSpec {
    int first = 0, last = 0;
    long gen = -1;  // -1: the first push
};

struct Scenario {
    std::string path, dir, name;
    std::string truth, config;
    std::vector<std::string> libraries;
    std::vector<std::pair<std::string, std::string>> options;  // EnsGen keys, in file order
    double t_end = 20;
    int n_points = 21;
    double noise = 0.05;
    int64_t noise_seed = 1;
    int holdout = 0;
    std::vector<PushSpec> pushes;
    bool expect = false;
    double expect_lo = 0, expect_hi = 1;
    double timeout_s = -1;
    int replicates = 1;
};

Scenario read_scenario(const std::string& path) {
    Scenario sc;
    sc.path = path;
    sc.dir = dir_of(path);
    std::string base = path.substr(path.find_last_of("/\\") == std::string::npos ? 0 : path.find_last_of("/\\") + 1);
    sc.name = base.substr(0, base.rfind('.'));
    std::istringstream in(slurp(path));
    std::string line;
    int ln = 0;
    auto fail = [&](const std::string& m) { throw std::runtime_error(path + ":" + std::to_string(ln) + ": " + m); };
    while (std::getline(in, line)) {
        ++ln;
        line = trim(line.substr(0, line.find('#')));
        if (line.empty()) continue;
        const size_t eq = line.find('=');
        if (eq == std::string::npos) fail("expected key = value");
        const std::string key = trim(line.substr(0, eq)), val = trim(line.substr(eq + 1));
        try {
            if (key == "ground_truth") sc.truth = resolve(sc.dir, val);
            else if (key == "process_library") sc.libraries.push_back(resolve(sc.dir, val));
            else if (key == "config") sc.config = resolve(sc.dir, val);
            else if (key == "t_end") sc.t_end = std::stod(val);
            else if (key == "n_points") sc.n_points = std::stoi(val);
            else if (key == "noise_rel_sigma") sc.noise = std::stod(val);
            else if (key == "noise_seed") sc.noise_seed = std::stoll(val);
            else if (key == "holdout_points") sc.holdout = std::stoi(val);
            else if (key == "timeout_s") sc.timeout_s = std::stod(val);
            else if (key == "replicates") sc.replicates = std::max(1, std::stoi(val));
            else if (key == "expect_coverage") {
                std::istringstream v(val);
                if (!(v >> sc.expect_lo >> sc.expect_hi)) fail("expect_coverage needs two numbers");
                sc.expect = true;
            } else if (key == "push") {
                PushSpec p;
                std::string range = val, at;
                const size_t g = val.find('@');
                if (g != std::string::npos) {
                    range = trim(val.substr(0, g));
                    at = trim(val.substr(g + 1));
                    if (at.rfind("gen", 0) != 0) fail("expected @gen N");
                    p.gen = std::stol(trim(at.substr(3)));
                }
                const size_t dots = range.find("..");
                if (dots == std::string::npos) fail("expected push = a..b");
                p.first = std::stoi(range.substr(0, dots));
                p.last = std::stoi(range.substr(dots + 2));
                sc.pushes.push_back(p);
            } else if (key.find('.') != std::string::npos) {
                sc.options.emplace_back(key, val);
            } else {
                fail("unknown key '" + key + "'");
            }
        } catch (const std::invalid_argument&) {
            fail("bad value for '" + key + "'");
        } catch (const std::out_of_range&) {
            fail("bad value for '" + key + "'");
        }
    }
    if (sc.truth.empty()) throw std::runtime_error(path + ": ground_truth is required");
    if (sc.libraries.empty()) throw std::runtime_error(path + ": process_library is required");
    if (sc.n_points < 2 || !(sc.t_end > 0)) throw std::runtime_error(path + ": need n_points >= 2 and t_end > 0");
    if (sc.holdout < 0 || sc.holdout >= sc.n_points) throw std::runtime_error(path + ": bad holdout_points");
    const int last_fit = sc.n_points - 1 - sc.holdout;
    if (sc.pushes.empty()) sc.pushes.push_back(PushSpec{0, last_fit, -1});
    for (size_t k = 0; k < sc.pushes.size(); ++k) {
        const PushSpec& p = sc.pushes[k];
        if (p.first < 0 || p.last < p.first || p.last > last_fit)
            throw std::runtime_error(path + ": push " + std::to_string(k + 1) + " must lie in 0.." + std::to_string(last_fit) +
                                     " (the points before the held-out ones)");
        if ((k == 0) != (p.gen < 0))
            throw std::runtime_error(path + ": the first push has no @gen and every later push needs one");
    }
    return sc;
}

// Sets an EnsGen key from text, by the key's type.
void set_option(ens_handle* h, const std::string& key, const std::string& val) {
    int64_t i;
    double d;
    int b;
    char* s = nullptr;
    int rc;
    if (ens_get_int(h, key.c_str(), &i) == ENS_OK) rc = ens_set_int(h, key.c_str(), std::stoll(val));
    else if (ens_get_double(h, key.c_str(), &d) == ENS_OK) rc = ens_set_double(h, key.c_str(), std::stod(val));
    else if (ens_get_bool(h, key.c_str(), &b) == ENS_OK) rc = ens_set_bool(h, key.c_str(), val == "true" || val == "1");
    else if (ens_get_string(h, key.c_str(), &s) == ENS_OK) {
        ens_free(s);
        rc = ens_set_string(h, key.c_str(), val.c_str());
    } else
        throw std::runtime_error(ens_last_error(h));
    if (rc != ENS_OK) throw std::runtime_error(ens_last_error(h));
}

void check(ens_handle* h, int rc, const char* what) {
    if (rc != ENS_OK) throw std::runtime_error(std::string(what) + ": " + ens_last_error(h));
}

// ---- Structural overlap -------------------------------------------------------------------------------------

std::set<std::string> topology_of(const Model& m) {
    std::set<std::string> t;
    for (const auto& r : m.reactions) {
        std::string s = reaction_signature(m, r);
        s = s.substr(s.find('{'));
        t.insert(s.substr(0, s.find(";i:")));
    }
    return t;
}

double jaccard(const std::set<std::string>& a, const std::set<std::string>& b) {
    if (a.empty() && b.empty()) return 1;
    size_t inter = 0;
    for (const auto& x : a) inter += b.count(x);
    return static_cast<double>(inter) / static_cast<double>(a.size() + b.size() - inter);
}

// Best Jaccard indices (structure, topology) over every way of naming the member's hidden species after the
// truth's: each hidden species of the truth goes to a distinct hidden species of the member in the same
// compartment, or to none (EnsGen names new hidden species H<k>, so ids alone never match).
// One line per member for the report: each reaction as template(consumed -> produced | rate-law-only species),
// with its multipliers as [template species].
std::string describe(const Model& m) {
    std::string out;
    auto name = [&](int s) { return m.species[static_cast<size_t>(s)].id; };
    for (const auto& r : m.reactions) {
        if (!out.empty()) out += "; ";
        out += r.origin + "(";
        for (size_t k = 0; k < r.consumed.size(); ++k) out += (k ? "+" : "") + name(r.consumed[k].species);
        out += "->";
        for (size_t k = 0; k < r.produced.size(); ++k) out += (k ? "+" : "") + name(r.produced[k].species);
        for (int x : r.influencing) out += "|" + name(x);
        out += ")";
        for (const auto& x : r.multipliers) out += "[" + x.origin + " " + name(x.species) + "]";
    }
    return out;
}

std::pair<double, double> overlap(const Model& truth, const Model& m) {
    std::vector<int> th, mh;
    for (size_t i = 0; i < truth.species.size(); ++i)
        if (truth.species[i].kind == SpeciesKind::Hidden) th.push_back(static_cast<int>(i));
    Model base = m;
    for (size_t i = 0; i < base.species.size(); ++i)
        if (base.species[i].kind == SpeciesKind::Hidden) {
            mh.push_back(static_cast<int>(i));
            base.species[i].id = "?" + std::to_string(i);
        }
    const std::vector<std::string> ts = signature(truth);
    const std::set<std::string> tsig(ts.begin(), ts.end()), ttop = topology_of(truth);
    auto comp = [](const Model& x, int s) {
        return x.compartments()[static_cast<size_t>(x.species[static_cast<size_t>(s)].compartment)].name;
    };
    std::pair<double, double> best{0, 0};
    std::vector<int> pick(th.size(), -1);
    std::vector<char> used(mh.size(), 0);
    std::function<void(size_t)> go = [&](size_t k) {
        if (k == th.size()) {
            Model c = base;
            for (size_t j = 0; j < th.size(); ++j)
                if (pick[j] >= 0)
                    c.species[static_cast<size_t>(mh[static_cast<size_t>(pick[j])])].id =
                        truth.species[static_cast<size_t>(th[j])].id;
            c.rebuild();
            const std::vector<std::string> cs = signature(c);
            best.first = std::max(best.first, jaccard(tsig, std::set<std::string>(cs.begin(), cs.end())));
            best.second = std::max(best.second, jaccard(ttop, topology_of(c)));
            return;
        }
        pick[k] = -1;
        go(k + 1);
        for (size_t j = 0; j < mh.size(); ++j)
            if (!used[j] && comp(base, mh[j]) == comp(truth, th[k])) {
                used[j] = 1;
                pick[k] = static_cast<int>(j);
                go(k + 1);
                used[j] = 0;
                pick[k] = -1;
            }
    };
    go(0);
    return best;
}

// ---- Forecast scores ------------------------------------------------------------------------------------------

double norm_cdf(double z) { return 0.5 * std::erfc(-z / std::sqrt(2.0)); }

// Quantile q of the equal-weight mixture of N(mu_m, sigma^2): the ensemble's predictive distribution for a noisy
// observation.
double mixture_quantile(const std::vector<double>& mu, double sigma, double q) {
    double lo = *std::min_element(mu.begin(), mu.end()) - 10 * sigma;
    double hi = *std::max_element(mu.begin(), mu.end()) + 10 * sigma;
    auto cdf = [&](double x) {
        double s = 0;
        for (double m : mu) s += norm_cdf((x - m) / sigma);
        return s / static_cast<double>(mu.size());
    };
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (lo + hi);
        (cdf(mid) < q ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

// Empirical quantile with linear interpolation (type 7).
double quantile(std::vector<double> v, double q) {
    std::sort(v.begin(), v.end());
    const double pos = q * static_cast<double>(v.size() - 1);
    const size_t a = static_cast<size_t>(std::floor(pos));
    const size_t b = std::min(a + 1, v.size() - 1);
    return v[a] + (pos - static_cast<double>(a)) * (v[b] - v[a]);
}

// CRPS of the equal-weight mixture of N(mu_m, sigma^2) at y (closed form for Gaussian mixtures).
double mixture_crps(const std::vector<double>& mu, double sigma, double y) {
    auto a = [](double m, double s) {  // E|X| for X ~ N(m, s^2)
        if (s <= 0) return std::fabs(m);
        const double z = m / s;
        return m * (2 * norm_cdf(z) - 1) + 2 * s * std::exp(-0.5 * z * z) / std::sqrt(2 * 3.14159265358979323846);
    };
    const double n = static_cast<double>(mu.size());
    double t1 = 0, t2 = 0;
    for (double m : mu) t1 += a(y - m, sigma);
    for (double m : mu)
        for (double k : mu) t2 += a(m - k, std::sqrt(2.0) * sigma);
    return t1 / n - 0.5 * t2 / (n * n);
}

// ---- One run --------------------------------------------------------------------------------------------------

struct Outcome {
    std::string report, csv, timings;  // report: one JSON object for this repeat
    bool complete = false;
    int members = 0, cases = 0, covered = 0, covered_clean = 0;
    std::vector<int> pit_hist = std::vector<int>(10, 0);
    double crps_sum = 0, struct_sum = 0, topo_sum = 0, seconds = 0;
    int failed_forecasts = 0;  // members whose simulation failed over the time grid
};

Outcome run(const Scenario& sc, int threads_override, int rep) {
    // Ground truth and synthetic data.
    Model truth;
    {
        Status st = import_antimony(slurp(sc.truth), sc.truth, truth);
        if (!st.ok()) throw std::runtime_error(st.message);
    }
    std::vector<std::string> observed;
    std::vector<int> obs_index;
    for (size_t i = 0; i < truth.species.size(); ++i)
        if (truth.species[i].kind == SpeciesKind::Observed) {
            observed.push_back(truth.species[i].id);
            obs_index.push_back(static_cast<int>(i));
        }
    const size_t np = static_cast<size_t>(sc.n_points), no = observed.size();
    std::vector<double> times(np);
    for (size_t k = 0; k < np; ++k) times[k] = sc.t_end * static_cast<double>(k) / static_cast<double>(np - 1);
    std::vector<double> y0, traj;
    for (const auto& s : truth.species) y0.push_back(s.initial);
    {
        Integrator integ;
        SimOptions o;
        o.rtol = 1e-10;
        o.atol = 1e-12;
        o.max_steps = 1000000;
        o.max_rhs_evals = 0;
        const SimResult r = integ.simulate(truth, y0, 0, times, traj, o);
        if (!r.ok()) throw std::runtime_error("the ground truth doesn't simulate");
    }
    const size_t ns = truth.species.size();
    std::vector<double> clean(np * no), noisy(np * no), sigma(no, 0);
    for (size_t k = 0; k < np; ++k)
        for (size_t j = 0; j < no; ++j) clean[k * no + j] = traj[k * ns + static_cast<size_t>(obs_index[j])];
    for (size_t j = 0; j < no; ++j) {
        for (size_t k = 0; k < np; ++k) sigma[j] = std::max(sigma[j], std::fabs(clean[k * no + j]));
        sigma[j] *= sc.noise;
    }
    Rng noise_rng(static_cast<uint64_t>(sc.noise_seed + rep));
    for (size_t k = 0; k < np; ++k)
        for (size_t j = 0; j < no; ++j) noisy[k * no + j] = clean[k * no + j] + sigma[j] * noise_rng.normal();

    // Mock upstream.
    const auto t_start = std::chrono::steady_clock::now();
    ens_handle* h = ens_create();
    if (!h) throw std::runtime_error("ens_create failed");
    struct Guard {
        ens_handle* h;
        ~Guard() { ens_destroy(h); }
    } guard{h};
    for (const auto& c : truth.compartments()) check(h, ens_add_compartment(h, c.name.c_str(), c.volume), "compartment");
    std::vector<const char*> names;
    for (const auto& s : observed) names.push_back(s.c_str());
    check(h, ens_set_observed_species(h, static_cast<int>(no), names.data()), "observed species");
    for (const auto& lib : sc.libraries) check(h, ens_load_process_library(h, lib.c_str()), "process library");
    if (!sc.config.empty()) check(h, ens_load_config(h, sc.config.c_str()), "config");
    for (const auto& [k, v] : sc.options) set_option(h, k, v);
    if (threads_override >= 0) check(h, ens_set_int(h, "threads", threads_override), "threads");
    {
        int64_t seed = 1;
        check(h, ens_get_int(h, "rng.seed", &seed), "rng.seed");
        check(h, ens_set_int(h, "rng.seed", seed + rep), "rng.seed");
    }
    if (sc.pushes.size() > 1) {
        std::string gens;
        for (size_t k = 1; k < sc.pushes.size(); ++k) gens += (k > 1 ? "," : "") + std::to_string(sc.pushes[k].gen);
        check(h, ens_set_string(h, "debug.push_at_generation", gens.c_str()), "debug.push_at_generation");
    }
    for (const auto& p : sc.pushes) {
        const size_t a = static_cast<size_t>(p.first), b = static_cast<size_t>(p.last) + 1;
        ens_timeseries ts{};
        ts.n_species = static_cast<int>(no);
        ts.species = names.data();
        ts.n_points = static_cast<int>(b - a);
        ts.times = times.data() + a;
        ts.values = noisy.data() + a * no;
        check(h, ens_push_data(h, &ts), "push");
    }
    const int wait_ms = sc.timeout_s < 0 ? -1 : static_cast<int>(sc.timeout_s * 1000);
    const int wrc = ens_wait(h, wait_ms);
    // A handle that stopped on its own (ensemble.max_failed_runs) still gets a report: state STOPPED and the error.
    const std::string wait_error = wrc == ENS_OK || wrc == ENS_TIMEOUT ? "" : ens_last_error(h);
    if (wrc == ENS_TIMEOUT) ens_stop(h);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    ens_status st{};
    check(h, ens_get_status(h, &st), "status");

    // Evaluator.
    Outcome out;
    out.complete = st.state == ENS_COMPLETE;
    int n = 0;
    check(h, ens_get_member_count(h, &n), "member count");
    const size_t fit_points = np - static_cast<size_t>(sc.holdout);
    std::vector<std::vector<double>> pred(static_cast<size_t>(n));  // per member: np x no
    std::ostringstream members;
    double mean_struct = 0, mean_topo = 0;
    for (int i = 0; i < n; ++i) {
        double f = 0;
        check(h, ens_get_member_fitness(h, i, &f), "member fitness");
        char* text = nullptr;
        check(h, ens_export_member_antimony(h, i, &text), "export");
        if (!g_members_dir.empty())  // --members: each member's model, to check it in another simulator
            write_file(g_members_dir + "/member_" + std::to_string(g_members_written++) + ".ant", text);
        Model m;
        Status s = import_antimony(text, "member", m);
        ens_free(text);
        if (!s.ok()) throw std::runtime_error("member " + std::to_string(i) + " doesn't import: " + s.message);
        const auto [js, jt] = overlap(truth, m);
        mean_struct += js;
        mean_topo += jt;
        // A member whose simulation fails over the whole grid (it may blow up past the fitted data) has no forecast:
        // it is left out of the predictive distribution and counted.
        pred[static_cast<size_t>(i)].assign(np * no, 0);
        const bool sim_ok = ens_simulate_member(h, i, static_cast<int>(np), times.data(), static_cast<int>(no),
                                                names.data(), pred[static_cast<size_t>(i)].data()) == ENS_OK;
        if (!sim_ok) {
            pred[static_cast<size_t>(i)].clear();
            ++out.failed_forecasts;
        }
        members << (i ? ",\n" : "") << "    {\"index\": " << i << ", \"fitness\": " << num(f)
                << ", \"forecast_ok\": " << (sim_ok ? "true" : "false")
                << ", \"reactions\": " << m.reactions.size() << ", \"structure_jaccard\": " << num(js)
                << ", \"topology_jaccard\": " << num(jt) << ", \"structure\": \"" << describe(m) << "\"}";
    }
    out.members = n;
    out.struct_sum = mean_struct;
    out.topo_sum = mean_topo;
    if (n > 0) {
        mean_struct /= n;
        mean_topo /= n;
    }

    // Forecast calibration on the held-out points, against the noisy observations (what the data would show). The
    // predictive distribution is the members' trajectories, each with the known observation noise.
    int covered = 0, covered_clean = 0, cases = 0;
    std::vector<int> pit_hist(10, 0);
    double crps = 0;
    std::ostringstream per_point;
    if (n > out.failed_forecasts) {
        for (size_t k = fit_points; k < np; ++k)
            for (size_t j = 0; j < no; ++j) {
                std::vector<double> mu;
                for (const auto& p : pred)
                    if (!p.empty()) mu.push_back(p[k * no + j]);
                const double y = noisy[k * no + j], yc = clean[k * no + j];
                const double lo = mixture_quantile(mu, sigma[j], 0.1), hi = mixture_quantile(mu, sigma[j], 0.9);
                const bool in = y >= lo && y <= hi;
                const double mlo = quantile(mu, 0.1), mhi = quantile(mu, 0.9);
                const bool in_clean = yc >= mlo && yc <= mhi;
                double pit = 0;
                for (double m : mu) pit += norm_cdf((y - m) / sigma[j]);
                pit /= static_cast<double>(mu.size());
                const double c = mixture_crps(mu, sigma[j], y);
                covered += in;
                covered_clean += in_clean;
                ++cases;
                ++pit_hist[static_cast<size_t>(std::min(9, static_cast<int>(pit * 10)))];
                crps += c;
                per_point << (cases > 1 ? ",\n" : "") << "      {\"t\": " << num(times[k]) << ", \"species\": "
                          << quote(observed[j]) << ", \"observed\": " << num(y) << ", \"truth\": " << num(yc)
                          << ", \"interval\": [" << num(lo) << ", " << num(hi) << "], \"covered\": "
                          << (in ? "true" : "false") << ", \"pit\": " << num(pit) << ", \"crps\": " << num(c) << "}";
            }
    }
    const double coverage = cases ? static_cast<double>(covered) / cases : std::nan("");
    out.cases = cases;
    out.covered = covered;
    out.covered_clean = covered_clean;
    out.pit_hist = pit_hist;
    out.crps_sum = crps;

    std::ostringstream r;
    r << "{\n  \"repeat\": " << rep << ",\n  \"noise_seed\": " << sc.noise_seed + rep
      << ",\n  \"state\": " << quote(st.state == ENS_COMPLETE ? "COMPLETE" : st.state == ENS_STOPPED ? "STOPPED" : "RUNNING")
      << ",\n  \"error\": " << quote(wait_error) << ",\n  \"data_version\": " << st.data_version << ",\n  \"members_target\": " << st.n_target
      << ",\n  \"members\": " << n << ",\n  \"failed_forecasts\": " << out.failed_forecasts
      << ",\n  \"failed_runs\": " << st.n_failed_runs
      << ",\n  \"data\": {\"observed\": [";
    for (size_t j = 0; j < no; ++j) r << (j ? ", " : "") << quote(observed[j]);
    r << "], \"points\": " << np << ", \"held_out\": " << sc.holdout << ", \"pushes\": " << sc.pushes.size()
      << ", \"noise_rel_sigma\": " << num(sc.noise) << "},\n"
      << "  \"structure\": {\"mean_structure_jaccard\": " << num(mean_struct)
      << ", \"mean_topology_jaccard\": " << num(mean_topo) << ", \"truth_reactions\": " << truth.reactions.size()
      << "},\n  \"forecast\": {\n    \"cases\": " << cases << ",\n    \"coverage_80\": " << num(coverage)
      << ",\n    \"coverage_80_truth_by_members\": " << num(cases ? static_cast<double>(covered_clean) / cases : std::nan(""))
      << ",\n    \"pit_histogram\": [";
    for (size_t b = 0; b < pit_hist.size(); ++b) r << (b ? ", " : "") << pit_hist[b];
    r << "],\n    \"mean_crps\": " << num(cases ? crps / cases : std::nan(""));
    r << ",\n    \"points\": [\n" << per_point.str() << "\n    ]\n  },\n  \"member_list\": [\n" << members.str()
      << "\n  ]\n}";
    out.report = r.str();

    std::ostringstream csv;
    csv << "t,species,truth,observed,held_out";
    for (int i = 0; i < n; ++i) csv << ",member_" << i;
    csv << "\n";
    for (size_t k = 0; k < np; ++k)
        for (size_t j = 0; j < no; ++j) {
            csv << num(times[k]) << "," << observed[j] << "," << num(clean[k * no + j]) << "," << num(noisy[k * no + j])
                << "," << (k >= fit_points ? 1 : 0);
            for (const auto& p : pred) csv << "," << (p.empty() ? std::string() : num(p[k * no + j]));
            csv << "\n";
        }
    out.csv = csv.str();
    out.seconds = secs;
    return out;
}

// Indents every line but the first (to nest a repeat's report in the scenario report).
std::string indent(const std::string& s, const std::string& pad) {
    std::string o;
    for (char c : s) {
        o += c;
        if (c == '\n') o += pad;
    }
    return o;
}

struct Result {
    std::string report, timings;
    std::vector<std::string> csvs;
    bool complete = true, coverage_ok = true;
};

Result run_scenario(const Scenario& sc, int threads) {
    Result res;
    std::vector<Outcome> reps;
    for (int k = 0; k < sc.replicates; ++k) reps.push_back(run(sc, threads, k));
    int members = 0, cases = 0, covered = 0, covered_clean = 0, failed_forecasts = 0;
    std::vector<int> pit(10, 0);
    double crps = 0, js = 0, jt = 0, secs = 0;
    for (const auto& o : reps) {
        res.complete = res.complete && o.complete;
        members += o.members;
        failed_forecasts += o.failed_forecasts;
        cases += o.cases;
        covered += o.covered;
        covered_clean += o.covered_clean;
        for (size_t b = 0; b < pit.size(); ++b) pit[b] += o.pit_hist[b];
        crps += o.crps_sum;
        js += o.struct_sum;
        jt += o.topo_sum;
        secs += o.seconds;
        res.csvs.push_back(o.csv);
    }
    const double coverage = cases ? static_cast<double>(covered) / cases : std::nan("");
    if (sc.expect) res.coverage_ok = cases > 0 && coverage >= sc.expect_lo && coverage <= sc.expect_hi;
    std::ostringstream r;
    r << "{\n  \"scenario\": " << quote(sc.name) << ",\n  \"ensgen_version\": " << quote(ens_version())
      << ",\n  \"replicates\": " << sc.replicates << ",\n  \"complete\": " << (res.complete ? "true" : "false")
      << ",\n  \"summary\": {\n    \"members\": " << members << ",\n    \"failed_forecasts\": " << failed_forecasts
      << ",\n    \"mean_structure_jaccard\": " << num(members ? js / members : std::nan(""))
      << ",\n    \"mean_topology_jaccard\": " << num(members ? jt / members : std::nan(""))
      << ",\n    \"forecast_cases\": " << cases << ",\n    \"coverage_80\": " << num(coverage)
      << ",\n    \"coverage_80_truth_by_members\": "
      << num(cases ? static_cast<double>(covered_clean) / cases : std::nan("")) << ",\n    \"pit_histogram\": [";
    for (size_t b = 0; b < pit.size(); ++b) r << (b ? ", " : "") << pit[b];
    r << "],\n    \"mean_crps\": " << num(cases ? crps / cases : std::nan(""));
    if (sc.expect)
        r << ",\n    \"expected_coverage\": [" << num(sc.expect_lo) << ", " << num(sc.expect_hi)
          << "],\n    \"coverage_ok\": " << (res.coverage_ok ? "true" : "false");
    r << "\n  },\n  \"repeats\": [\n    ";
    for (size_t k = 0; k < reps.size(); ++k) r << (k ? ",\n    " : "") << indent(reps[k].report, "    ");
    r << "\n  ]\n}\n";
    res.report = r.str();
    std::ostringstream tm;
    tm << "{\"scenario\": " << quote(sc.name) << ", \"wall_seconds\": " << num(secs)
       << ", \"seconds_per_member\": " << num(members ? secs / members : std::nan("")) << "}\n";
    res.timings = tm.str();
    return res;
}

void write_file(const std::string& path, const std::string& text) {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot write " + path + " (does the directory exist?)");
    f << text;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: ensgen_harness SCENARIO [--out DIR] [--repeat N] [--threads N] [--members DIR]\n");
        return 2;
    }
    std::string out_dir = ".";
    int repeat = 1, threads = -1;
    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
        else if (a == "--repeat" && i + 1 < argc) repeat = std::atoi(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) threads = std::atoi(argv[++i]);
        else if (a == "--members" && i + 1 < argc) g_members_dir = argv[++i];
        else {
            std::fprintf(stderr, "unknown option %s\n", a.c_str());
            return 2;
        }
    }
    try {
        const Scenario sc = read_scenario(argv[1]);
        Result first;
        for (int k = 0; k < std::max(repeat, 1); ++k) {
            Result o = run_scenario(sc, threads);
            std::printf("%s run %d: %s", sc.name.c_str(), k + 1, o.timings.c_str());
            if (k == 0) {
                first = std::move(o);
            } else if (o.report != first.report) {
                std::fprintf(stderr, "%s: run %d's report differs from run 1's\n", sc.name.c_str(), k + 1);
                return 1;
            }
        }
        write_file(out_dir + "/" + sc.name + ".report.json", first.report);
        for (size_t k = 0; k < first.csvs.size(); ++k)
            write_file(out_dir + "/" + sc.name + (first.csvs.size() > 1 ? ".r" + std::to_string(k) : std::string()) +
                           ".trajectories.csv",
                       first.csvs[k]);
        write_file(out_dir + "/" + sc.name + ".timings.json", first.timings);
        std::fputs(first.report.substr(0, first.report.find("\"repeats\"")).c_str(), stdout);
        std::printf("...\n");
        if (!first.complete) {
            std::fprintf(stderr, "%s: the ensemble did not complete\n", sc.name.c_str());
            return 1;
        }
        if (!first.coverage_ok) {
            std::fprintf(stderr, "%s: 80%% interval coverage outside the expected range\n", sc.name.c_str());
            return 1;
        }
        if (repeat > 1) std::printf("%s: %d runs, identical reports\n", sc.name.c_str(), repeat);
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "ensgen_harness: %s\n", e.what());
        return 1;
    }
}
