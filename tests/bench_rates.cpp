// M1 microbenchmark (spec section 14): time to evaluate every reaction rate of a model once, which the ODE
// right-hand side does on every call. The spec names R2, "~8-species model from the existing evolver's
// benchmark"; that model isn't defined yet, so this uses BIOMD0000000427 (21 species, 22 reactions), the
// first test model. Prints the result; fails only if the rates are wrong.
#include "model.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "data/bianconi2012.inc"

using namespace ensgen;

namespace {

std::vector<std::string> words(const char* s) {
    std::vector<std::string> out;
    std::istringstream in(s);
    for (std::string w; in >> w;) out.push_back(w);
    return out;
}

double param_value(const std::string& name) {
    for (const auto& p : kBianconiParams)
        if (name == p.name) return p.value;
    std::fprintf(stderr, "no value for parameter %s\n", name.c_str());
    std::exit(1);
}

Model build() {
    auto comps = std::make_shared<const std::vector<Compartment>>(std::vector<Compartment>{{"cell", 1.0}});
    Model m(comps);
    std::vector<std::string> names;
    for (size_t i = 0; i < sizeof kBianconiSpecies / sizeof kBianconiSpecies[0]; ++i) {
        names.push_back(kBianconiSpecies[i]);
        m.add_species(Species{names.back(), names.back(), 0, SpeciesKind::Observed, kBianconiInitial[i], 0, 0, ""});
    }
    std::vector<int> all(names.size());
    for (size_t i = 0; i < all.size(); ++i) all[i] = static_cast<int>(i);
    for (const auto& r : kBianconiReactions) {
        Expression e;
        ParseError err;
        if (!Expression::parse_collecting_params(r.rate, names, e, err)) {
            std::fprintf(stderr, "%s: column %d: %s\n", r.id, err.column, err.message.c_str());
            std::exit(1);
        }
        std::vector<ParamValue> vals;
        for (const auto& p : e.param_names()) {
            double v = param_value(p);
            vals.push_back({v, v / 100, v * 100});
        }
        std::vector<Stoich> consumed, produced;
        for (const auto& w : words(r.consumed)) consumed.push_back({m.find_species(w), 1});
        for (const auto& w : words(r.produced)) produced.push_back({m.find_species(w), 1});
        m.add_reaction(r.id, r.id, e, all, consumed, produced, vals);
    }
    m.rebuild();
    return m;
}

}  // namespace

int main() {
    Model m = build();
    std::vector<double> conc(m.species.size()), rates(m.reactions.size()), stack(m.stack_size());
    for (size_t i = 0; i < conc.size(); ++i) conc[i] = m.species[i].initial + 1000.0 * (i + 1);

    // Check one rate by hand: ERK_activationBy_Mek = Mek_active*k*ERK/(KM + ERK).
    m.eval_rates(conc.data(), rates.data(), stack.data());
    int j = m.find_reaction("ERK_activationBy_Mek");
    double mek = conc[m.find_species("Mek_active")], erk = conc[m.find_species("ERK")];
    double want = mek * 9.85367 * erk / (1007340 + erk);
    if (std::fabs(rates[j] - want) > 1e-12 * std::fabs(want)) {
        std::fprintf(stderr, "wrong rate: %.17g, expected %.17g\n", rates[j], want);
        return 1;
    }
    for (double r : rates)
        if (!std::isfinite(r)) return 1;

    using clock = std::chrono::steady_clock;
    const int n = 200000;
    double sink = 0;
    auto t0 = clock::now();
    for (int i = 0; i < n; ++i) {
        conc[0] += 1e-9;  // keep the compiler from hoisting the work
        m.eval_rates(conc.data(), rates.data(), stack.data());
        sink += rates[i % rates.size()];
    }
    double ns = std::chrono::duration<double, std::nano>(clock::now() - t0).count() / n;
    size_t instr = 0;
    for (const auto& p : m.rate_programs) instr += p.code.size();
#ifdef NDEBUG
    const char* build_type = "optimized";
#else
    const char* build_type = "debug (not representative)";
#endif
    std::printf("BIOMD0000000427 rate evaluation, %s build\n", build_type);
    std::printf("  %zu species, %zu reactions, %zu bytecode instructions\n", m.species.size(), m.reactions.size(),
                instr);
    std::printf("  %.1f ns per evaluation of all rates (%.2f ns per reaction, %.2f ns per instruction)\n", ns,
                ns / m.reactions.size(), ns / instr);
    std::printf("  (checksum %g)\n", sink);
    return 0;
}
