// M5 acceptance tests for random numbers and mutation (spec sections 7, 11 and 14).
#include "doctest.h"
#include "mutate.hpp"
#include "rng.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

const ProcessLibrary& pool() {
    static ProcessLibrary lib = [] {
        ProcessLibrary l;
        Status s = l.load_file(std::string(ENSGEN_TEST_DATADIR) + "/bianconi2012_pool.ant");
        REQUIRE(s.ok());
        return l;
    }();
    return lib;
}

// Two compartments, so transport has somewhere to go: the library's "cell" and a "blood" compartment.
std::shared_ptr<const std::vector<Compartment>> comps() {
    static auto c = std::make_shared<const std::vector<Compartment>>(std::vector<Compartment>{{"cell", 1.0}, {"blood", 5.0}});
    return c;
}

MutationSettings small_limits() {
    MutationSettings s;
    s.max_reactions = 12;
    s.max_hidden = 5;
    s.init_reactions = 6;
    return s;
}

MutationContext context(MutationSettings s = small_limits()) {
    return MutationContext(pool(), comps(), {"ERK_cell", "AKT_active_cell", "Ras_cell", "X_blood"}, 1e-3, 1e6, s);
}

Model with_reactions(const MutationContext& ctx, Rng& rng, int n) {
    Model m = ctx.empty_model();
    for (int tries = 0; static_cast<int>(m.reactions.size()) < n && tries < 200; ++tries)
        apply_operator(m, Operator::AddReaction, ctx, rng);
    REQUIRE(static_cast<int>(m.reactions.size()) == n);
    return m;
}

std::vector<int> bound_species(const Reaction& r) {
    std::vector<int> v;
    for (const auto& s : r.consumed) v.push_back(s.species);
    for (const auto& s : r.produced) v.push_back(s.species);
    for (int s : r.influencing) v.push_back(s);
    return v;
}

}  // namespace

TEST_CASE("rng: reproducible, in range, and seeded per run from (seed, slot, attempt)") {
    Rng a(42), b(42), c(43);
    for (int i = 0; i < 100; ++i) CHECK(a.next() == b.next());
    CHECK(Rng(42).next() != c.next());
    Rng r(7);
    double sum = 0, sum2 = 0;
    const int n = 100000;
    std::vector<int> counts(5, 0);
    for (int i = 0; i < n; ++i) {
        double u = r.uniform();
        CHECK_MESSAGE((u >= 0 && u < 1), "uniform out of range");
        double z = r.normal();
        sum += z;
        sum2 += z * z;
        ++counts[static_cast<size_t>(r.index(5))];
    }
    CHECK(std::fabs(sum / n) < 0.02);
    CHECK(std::fabs(sum2 / n - 1) < 0.02);
    for (int k : counts) CHECK(std::fabs(k / double(n) - 0.2) < 0.01);
    for (int i = 0; i < 1000; ++i) {
        double v = r.log_uniform(1e-3, 1e3);
        CHECK((v >= 1e-3 && v <= 1e3));
    }
    CHECK(r.weighted({0, 0, 3}) == 2);
    CHECK(r.weighted({0, 0}) == -1);
    std::set<uint64_t> seeds;
    for (int slot = 0; slot < 10; ++slot)
        for (int attempt = 0; attempt < 10; ++attempt) seeds.insert(Rng::run_seed(1, slot, attempt));
    CHECK(seeds.size() == 100);
    CHECK(Rng::run_seed(1, 2, 3) == Rng::run_seed(1, 2, 3));
    CHECK(Rng::run_seed(1, 2, 3) != Rng::run_seed(2, 2, 3));
}

TEST_CASE("context: library sorted by use, observed species placed") {
    MutationContext ctx = context();
    CHECK(ctx.curated.size() == 22);
    CHECK(ctx.transport.size() == 2);   // A_TRANS, A_EXCH
    CHECK(ctx.anonymous.size() == 11);
    CHECK(ctx.modifiers.size() == 3);
    Model m = ctx.empty_model();
    REQUIRE(m.species.size() == 4);
    CHECK(m.species[3].entity == "X");
    CHECK(m.species[3].compartment == 1);
    CHECK(validate_model(m, ctx) == "");
    CHECK_THROWS_AS(MutationContext(pool(), comps(), {"ERK"}, 1e-3, 1e6, small_limits()), std::invalid_argument);
}

TEST_CASE("property: 10,000 random mutations on random models always give a valid model") {
    for (bool from_data : {true, false}) {
        MutationSettings s = small_limits();
        s.structural_prob = 0.6;
        s.weights[6] = 1;  // rebind
        s.observed_from_data = from_data;
        MutationContext ctx = context(s);
        Rng rng(from_data ? 1 : 2);
        std::map<Operator, int> seen;
        int mutations = 0;
        for (int model = 0; model < 100; ++model) {
            Model m = random_model(ctx, rng);
            REQUIRE(validate_model(m, ctx) == "");
            for (int k = 0; k < 100; ++k, ++mutations) {
                ++seen[mutate(m, ctx, rng)];
                std::string why = validate_model(m, ctx);
                if (!why.empty()) {
                    FAIL_CHECK("model ", model, ", mutation ", k, ": ", why);
                    break;
                }
            }
        }
        CHECK(mutations == 10000);
        for (int op = 0; op <= static_cast<int>(Operator::Parameters); ++op) {
            CAPTURE(operator_name(static_cast<Operator>(op)));
            CHECK(seen[static_cast<Operator>(op)] > 20);
        }
    }
}

TEST_CASE("connectivity: no subnetwork without an observed species, unless switched off") {
    for (bool require : {true, false}) {
        MutationSettings s = small_limits();
        s.structural_prob = 0.6;
        s.new_hidden_prob = 0.5;  // many new hidden species, so floating parts would be common
        s.require_connected = require;
        MutationContext ctx = context(s);
        Rng rng(11);
        int floating_models = 0;
        for (int model = 0; model < 50; ++model) {
            Model m = random_model(ctx, rng);
            bool floating = unanchored_species(m) > 0;
            for (int k = 0; k < 100; ++k) {
                mutate(m, ctx, rng);
                floating = floating || unanchored_species(m) > 0;
            }
            floating_models += floating ? 1 : 0;
        }
        CAPTURE(require);
        if (require)
            CHECK(floating_models == 0);
        else
            CHECK(floating_models > 0);
    }
}

TEST_CASE("connectivity: unanchored species counts species cut off from every observed species") {
    MutationContext ctx = context();
    Rng rng(5);
    Model m = with_reactions(ctx, rng, 3);
    CHECK(unanchored_species(m) == 0);
    // Copy one reaction onto two new hidden species: those two are cut off.
    Species h = m.species.back();
    h.kind = SpeciesKind::Hidden;
    h.id = "Q1_cell", h.entity = "Q1", h.compartment = 0;
    int q1 = m.add_species(h);
    h.id = "Q2_cell", h.entity = "Q2";
    int q2 = m.add_species(h);
    CHECK(unanchored_species(m) == 2);  // species in no reaction count too
    const ProcessEntry* e = nullptr;
    for (const ProcessEntry* x : ctx.anonymous)
        if (x->species.size() == 2 && x->consumed.size() == 1 && x->produced.size() == 1) e = x;
    REQUIRE(e);
    std::vector<int> slots(2);
    slots[static_cast<size_t>(e->consumed[0].slot)] = q1;
    slots[static_cast<size_t>(e->produced[0].slot)] = q2;
    std::vector<ParamValue> v;
    for (const auto& p : e->params) v.push_back({1, p.lower, p.upper});
    m.add_reaction("J99", e->id, e->rate, slots, {{q1, 1}}, {{q2, 1}}, v);
    CHECK(unanchored_species(m) == 2);
    // A regulator from an observed species ties them to the rest.
    const ProcessEntry& mod = *ctx.modifiers[0];
    std::vector<ParamValue> mv;
    for (const auto& p : mod.params) mv.push_back({1, p.lower, p.upper});
    m.add_multiplier(static_cast<int>(m.reactions.size()) - 1, mod.multiplier, mod.id, mod.rate,
                     m.find_species("ERK_cell"), mv);
    CHECK(unanchored_species(m) == 0);
}

TEST_CASE("connectivity: a species only in a rate law (a modifier) links its subnetwork") {
    // Lucian Smith: the connectivity check must count modifier species, not just reactants and products.
    MutationContext ctx = context();
    Rng rng(5);
    Model m = with_reactions(ctx, rng, 3);
    REQUIRE(unanchored_species(m) == 0);
    const ProcessEntry* kill = nullptr;  // X => with Y in the rate law only
    for (const ProcessEntry* x : ctx.anonymous)
        if (x->consumed.size() == 1 && x->produced.empty() && x->species.size() == 2) kill = x;
    REQUIRE(kill);
    const int x_slot = kill->consumed[0].slot, y_slot = 1 - x_slot;
    Species h = m.species.back();
    h.kind = SpeciesKind::Hidden;
    h.id = "Q1_cell", h.entity = "Q1", h.compartment = 0;
    const int q1 = m.add_species(h);
    h.id = "Q2_cell", h.entity = "Q2";
    const int q2 = m.add_species(h);
    std::vector<ParamValue> v;
    for (const auto& p : kill->params) v.push_back({1, p.lower, p.upper});
    auto add = [&](int x, int y) {
        std::vector<int> slots(2);
        slots[static_cast<size_t>(x_slot)] = x;
        slots[static_cast<size_t>(y_slot)] = y;
        Model c = m;
        c.add_reaction("J99", kill->id, kill->rate, slots, {{x, 1}}, {}, v);
        c.remove_unused();
        return c;
    };
    // Q1 => with hidden Q2 as the modifier: both cut off. With observed ERK as the modifier: Q1 is linked.
    CHECK(unanchored_species(add(q1, q2)) == 2);
    CHECK(unanchored_species(add(q1, m.find_species("ERK_cell"))) == 0);
}

TEST_CASE("connectivity: a seed's subnetworks without an observed species are pruned") {
    MutationContext ctx = context();
    Rng rng(5);
    Model m = with_reactions(ctx, rng, 3);
    const size_t before = m.reactions.size();
    Species h = m.species.back();
    h.kind = SpeciesKind::Hidden;
    h.id = "Q1_cell", h.entity = "Q1", h.compartment = 0;
    const int q1 = m.add_species(h);
    h.id = "Q2_cell", h.entity = "Q2";
    const int q2 = m.add_species(h);
    const ProcessEntry* e = nullptr;
    for (const ProcessEntry* x : ctx.anonymous)
        if (x->species.size() == 2 && x->consumed.size() == 1 && x->produced.size() == 1) e = x;
    REQUIRE(e);
    std::vector<int> slots(2);
    slots[static_cast<size_t>(e->consumed[0].slot)] = q1;
    slots[static_cast<size_t>(e->produced[0].slot)] = q2;
    std::vector<ParamValue> v;
    for (const auto& p : e->params) v.push_back({1, p.lower, p.upper});
    m.add_reaction("J99", e->id, e->rate, slots, {{q1, 1}}, {{q2, 1}}, v);
    m.rebuild();
    REQUIRE(unanchored_species(m) == 2);

    Model seed = prepare_seed(m, ctx);
    CHECK(seed.reactions.size() == before);
    CHECK(unanchored_species(seed) == 0);
    CHECK(seed.find_species("Q1_cell") < 0);
    CHECK(seed.find_species("Q2_cell") < 0);
    // Every later change keeps it that way.
    for (int k = 0; k < 500; ++k) {
        mutate(seed, ctx, rng);
        REQUIRE(unanchored_species(seed) == 0);
    }
}

TEST_CASE("random initialization: every observed species is in a reaction") {
    MutationContext ctx = context();
    Rng rng(3);
    for (int i = 0; i < 50; ++i) {
        Model m = random_model(ctx, rng);
        CHECK(static_cast<int>(m.reactions.size()) >= ctx.settings().init_reactions);
        for (const auto& id : ctx.observed()) {
            int s = m.find_species(id);
            bool in = false;
            for (const auto& r : m.reactions) {
                auto b = bound_species(r);
                in = in || std::find(b.begin(), b.end(), s) != b.end();
            }
            CHECK_MESSAGE(in, id, " is in no reaction");
        }
    }
}

TEST_CASE("add reaction: curated at source values, anonymous log-uniform within bounds, new hidden species") {
    SUBCASE("curated") {
        MutationSettings s = small_limits();
        s.curated_fraction = 1;
        MutationContext ctx = context(s);
        Rng rng(4);
        Model m = ctx.empty_model();
        REQUIRE(apply_operator(m, Operator::AddReaction, ctx, rng));
        const Reaction& r = m.reactions[0];
        const ProcessEntry* e = ctx.entry(r.origin);
        REQUIRE(e != nullptr);
        CHECK(e->kind == ProcessKind::Curated);
        CHECK(r.source == e->source);
        for (size_t k = 0; k < r.params.size(); ++k) CHECK(m.param_values[static_cast<size_t>(r.params[k])] == e->params[k].value);
        // The curated process's species are added, named as in the library.
        for (const auto& sp : e->species) CHECK(m.find_species(sp.name) >= 0);
    }
    SUBCASE("anonymous, every role a new hidden species") {
        MutationSettings s = small_limits();
        s.curated_fraction = 0;
        s.new_hidden_prob = 1;
        s.max_hidden = 50;
        s.require_connected = false;  // a reaction of new hidden species only is a floating subnetwork
        MutationContext ctx = context(s);
        Rng rng(5);
        Model m = ctx.empty_model();
        REQUIRE(apply_operator(m, Operator::AddReaction, ctx, rng));
        const Reaction& r = m.reactions[0];
        const ProcessEntry* e = ctx.entry(r.origin);
        REQUIRE(e != nullptr);
        CHECK(e->kind == ProcessKind::Anonymous);
        for (int x : bound_species(r)) CHECK(m.species[static_cast<size_t>(x)].kind == SpeciesKind::Hidden);
        for (size_t k = 0; k < r.params.size(); ++k) {
            double v = m.param_values[static_cast<size_t>(r.params[k])];
            CHECK((v >= e->params[k].lower && v <= e->params[k].upper));
        }
        // All species of a non-transport reaction share one compartment.
        std::set<int> c;
        for (int x : bound_species(r)) c.insert(m.species[static_cast<size_t>(x)].compartment);
        CHECK(c.size() == 1);
    }
    SUBCASE("at the size limit nothing is added and the model is unchanged") {
        MutationContext ctx = context();
        Rng rng(6);
        Model m = with_reactions(ctx, rng, ctx.settings().max_reactions);
        Model before = m;
        CHECK_FALSE(apply_operator(m, Operator::AddReaction, ctx, rng));
        CHECK(signature(m) == signature(before));
        CHECK(m.param_values == before.param_values);
    }
}

TEST_CASE("remove reaction deletes one, with its unused parameters and hidden species") {
    MutationContext ctx = context();
    Rng rng(7);
    Model m = with_reactions(ctx, rng, 5);
    const size_t n = m.reactions.size();
    REQUIRE(apply_operator(m, Operator::RemoveReaction, ctx, rng));
    CHECK(m.reactions.size() == n - 1);
    CHECK(validate_model(m, ctx) == "");  // includes: no unused parameter or hidden species
    Model empty = ctx.empty_model();
    CHECK_FALSE(apply_operator(empty, Operator::RemoveReaction, ctx, rng));
}

TEST_CASE("change rate law keeps the bindings and multipliers and switches to a template of the same roles") {
    MutationSettings s = small_limits();
    s.curated_fraction = 0;
    MutationContext ctx = context(s);
    Rng rng(8);
    int checked = 0;
    for (int trial = 0; trial < 200 && checked < 20; ++trial) {
        Model m = with_reactions(ctx, rng, 3);
        apply_operator(m, Operator::AddRegulator, ctx, rng);
        Model before = m;
        if (!apply_operator(m, Operator::ChangeRateLaw, ctx, rng)) continue;
        int changed = -1;
        for (size_t j = 0; j < m.reactions.size(); ++j)
            if (m.reactions[j].origin != before.reactions[j].origin) changed = static_cast<int>(j);
        REQUIRE(changed >= 0);
        const Reaction& a = before.reactions[static_cast<size_t>(changed)];
        const Reaction& b = m.reactions[static_cast<size_t>(changed)];
        auto ids = [](const Model& mm, const Reaction& r) {
            std::vector<std::string> v;
            for (int x : bound_species(r)) v.push_back(mm.species[static_cast<size_t>(x)].id);
            return v;
        };
        CHECK(ids(before, a) == ids(m, b));
        CHECK(a.id == b.id);
        CHECK(a.multipliers.size() == b.multipliers.size());
        CHECK(ctx.entry(b.origin)->kind == ProcessKind::Anonymous);
        CHECK(validate_model(m, ctx) == "");
        ++checked;
    }
    CHECK(checked == 20);
}

TEST_CASE("add and remove regulator") {
    MutationContext ctx = context();
    Rng rng(9);
    Model m = with_reactions(ctx, rng, 3);
    CHECK_FALSE(apply_operator(m, Operator::RemoveRegulator, ctx, rng));  // nothing to act on
    REQUIRE(apply_operator(m, Operator::AddRegulator, ctx, rng));
    REQUIRE(apply_operator(m, Operator::AddRegulator, ctx, rng));
    REQUIRE(apply_operator(m, Operator::AddRegulator, ctx, rng));
    int total = 0;
    for (const auto& r : m.reactions) {
        int comp = m.species[static_cast<size_t>(!r.consumed.empty() ? r.consumed[0].species : r.produced[0].species)].compartment;
        for (const auto& x : r.multipliers) {
            ++total;
            CHECK(m.species[static_cast<size_t>(x.species)].compartment == comp);
            CHECK(ctx.entry(x.origin)->kind == ProcessKind::Modifier);
            CHECK(ctx.entry(x.origin)->multiplier == x.type);
        }
    }
    CHECK(total == 3);
    REQUIRE(apply_operator(m, Operator::RemoveRegulator, ctx, rng));
    int after = 0;
    for (const auto& r : m.reactions) after += static_cast<int>(r.multipliers.size());
    CHECK(after == 2);
    CHECK(validate_model(m, ctx) == "");  // includes: remaining multiplier parameters numbered m1, m2, ...
}

TEST_CASE("add transport connects an entity to another compartment") {
    MutationContext ctx = context();
    Rng rng(10);
    Model m = with_reactions(ctx, rng, 2);
    REQUIRE(apply_operator(m, Operator::AddTransport, ctx, rng));
    const Reaction& r = m.reactions.back();
    CHECK((r.origin == "A_TRANS" || r.origin == "A_EXCH"));
    const Species& a = m.species[static_cast<size_t>(r.consumed[0].species)];
    const Species& b = m.species[static_cast<size_t>(r.produced[0].species)];
    CHECK(a.entity == b.entity);
    CHECK(a.compartment != b.compartment);
    CHECK(b.id == b.entity + "_" + m.compartments()[static_cast<size_t>(b.compartment)].name);

    // One compartment: nowhere to go.
    auto one = std::make_shared<const std::vector<Compartment>>(std::vector<Compartment>{{"cell", 1.0}});
    MutationContext c1(pool(), one, {"ERK_cell"}, 1e-3, 1e6, small_limits());
    Model m1 = c1.empty_model();
    apply_operator(m1, Operator::AddReaction, c1, rng);
    CHECK_FALSE(apply_operator(m1, Operator::AddTransport, c1, rng));
}

TEST_CASE("parameter mutation: within bounds; probability 0 changes nothing, 1 changes everything") {
    MutationSettings s = small_limits();
    s.per_param_prob = 0;
    MutationContext none = context(s);
    Rng rng(11);
    Model m = with_reactions(none, rng, 4);
    Model before = m;
    mutate_parameters(m, none, rng);
    CHECK(m.param_values == before.param_values);

    s.per_param_prob = 1;
    s.param_scale = 0.5;
    MutationContext all = context(s);
    mutate_parameters(m, all, rng);
    for (size_t i = 0; i < m.params.size(); ++i) {
        // Every parameter moved, unless the step was clamped back to the bound it started on.
        bool at_bound = before.param_values[i] == m.params[i].lower || before.param_values[i] == m.params[i].upper;
        CHECK((m.param_values[i] != before.param_values[i] || at_bound));
        CHECK((m.param_values[i] >= m.params[i].lower && m.param_values[i] <= m.params[i].upper));
    }
    for (size_t i = 0; i < m.species.size(); ++i)
        if (m.species[i].kind == SpeciesKind::Hidden) CHECK(m.species[i].initial != before.species[i].initial);
        else CHECK(m.species[i].initial == before.species[i].initial);  // observed: from the data

    // A huge step is clamped to the bounds.
    s.param_scale = 50;
    MutationContext wild = context(s);
    for (int k = 0; k < 20; ++k) mutate_parameters(m, wild, rng);
    CHECK(validate_model(m, wild) == "");
}

TEST_CASE("random initialization: covering the observed species comes before init.reactions") {
    MutationSettings s = small_limits();
    s.init_reactions = 1;  // fewer than covering four observed species in two compartments needs
    MutationContext ctx = context(s);
    Rng rng(21);
    for (int k = 0; k < 20; ++k) {
        Model m = random_model(ctx, rng);
        CHECK(m.reactions.size() >= 2);  // one reaction can't involve species of both compartments' sets
        for (const auto& id : ctx.observed()) {
            const int sp = m.find_species(id);
            bool in_reaction = false;
            for (const auto& r : m.reactions)
                for (int x : bound_species(r)) in_reaction = in_reaction || x == sp;
            CAPTURE(id);
            CHECK(in_reaction);
        }
    }
}

TEST_CASE("random initialization: an observed species that can't be put in a reaction is an error") {
    MutationSettings s = small_limits();
    s.max_reactions = 1;  // too few for four observed species in two compartments
    MutationContext ctx = context(s);
    Rng rng(21);
    bool thrown = false;
    try {
        random_model(ctx, rng);
    } catch (const std::invalid_argument& e) {
        thrown = true;
        const std::string what = e.what();
        CAPTURE(what);
        CHECK(what.find("network.max_reactions (1)") != std::string::npos);
        CHECK(what.find("observed species '") != std::string::npos);
    }
    CHECK(thrown);
}
