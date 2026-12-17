#include "mutate.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace ensgen {

MutationSettings mutation_settings(const Config& c) {
    auto d = [&](const char* k) {
        Value v;
        c.get(k, KeyType::Double, v);
        return std::get<double>(v);
    };
    auto i = [&](const char* k) {
        Value v;
        c.get(k, KeyType::Int, v);
        return static_cast<int>(std::get<int64_t>(v));
    };
    Value b;
    c.get("init.observed_from_data", KeyType::Bool, b);
    MutationSettings s;
    s.structural_prob = d("mutate.structural.prob");
    s.per_param_prob = d("mutate.param.per_param_prob");
    s.param_scale = d("mutate.param.scale");
    s.curated_fraction = d("mutate.curated_fraction");
    s.new_hidden_prob = d("mutate.new_hidden_species.prob");
    const char* w[6] = {"mutate.add_reaction.weight",  "mutate.remove_reaction.weight",
                        "mutate.change_ratelaw.weight", "mutate.add_regulator.weight",
                        "mutate.remove_regulator.weight", "mutate.add_transport.weight"};
    for (int k = 0; k < 6; ++k) s.weights[k] = d(w[k]);
    s.weights[6] = d("mutate.rebind.weight");
    s.new_param_span = d("mutate.new_param.span");
    s.max_reactions = i("network.max_reactions");
    s.max_hidden = i("network.max_hidden_species");
    s.init_reactions = i("init.reactions");
    s.observed_from_data = std::get<bool>(b);
    c.get("mutate.require_connected", KeyType::Bool, b);
    s.require_connected = std::get<bool>(b);
    return s;
}

const char* operator_name(Operator op) {
    switch (op) {
        case Operator::AddReaction: return "add reaction";
        case Operator::RemoveReaction: return "remove reaction";
        case Operator::ChangeRateLaw: return "change rate law";
        case Operator::AddRegulator: return "add regulator";
        case Operator::RemoveRegulator: return "remove regulator";
        case Operator::AddTransport: return "add transport";
        case Operator::Rebind: return "rebind";
        case Operator::Parameters: return "parameters";
    }
    return "?";
}

namespace {

bool ends_with(const std::string& s, const std::string& suffix) {
    return s.size() > suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

// A transport template binds the same entity in two compartments: placeholders <P>_a (consumed) and <P>_b.
bool is_transport(const ProcessEntry& e) {
    if (e.species.size() != 2 || e.consumed.size() != 1 || e.produced.size() != 1) return false;
    const std::string& a = e.species[static_cast<size_t>(e.consumed[0].slot)].name;
    const std::string& b = e.species[static_cast<size_t>(e.produced[0].slot)].name;
    return ends_with(a, "_a") && ends_with(b, "_b") && a.substr(0, a.size() - 2) == b.substr(0, b.size() - 2);
}

struct RoleSignature {
    std::vector<double> consumed, produced;
    size_t influencing = 0;
    bool operator==(const RoleSignature& o) const {
        return consumed == o.consumed && produced == o.produced && influencing == o.influencing;
    }
};

RoleSignature roles(const ProcessEntry& e) {
    RoleSignature r;
    for (const auto& s : e.consumed) r.consumed.push_back(s.coeff);
    for (const auto& s : e.produced) r.produced.push_back(s.coeff);
    r.influencing = e.influencing.size();
    return r;
}

RoleSignature roles(const Reaction& x) {
    RoleSignature r;
    for (const auto& s : x.consumed) r.consumed.push_back(s.coeff);
    for (const auto& s : x.produced) r.produced.push_back(s.coeff);
    r.influencing = x.influencing.size();
    return r;
}

std::string next_reaction_id(const Model& m) {
    long best = 0;
    for (const auto& r : m.reactions)
        if (r.id.size() > 1 && r.id[0] == 'J' &&
            std::all_of(r.id.begin() + 1, r.id.end(), [](char c) { return c >= '0' && c <= '9'; }))
            best = std::max(best, std::stol(r.id.substr(1)));
    return "J" + std::to_string(best + 1);
}

int reaction_compartment(const Model& m, const Reaction& r) {
    int s0 = !r.consumed.empty() ? r.consumed[0].species : r.produced[0].species;
    return m.species[static_cast<size_t>(s0)].compartment;
}

int add_hidden(Model& m, const MutationContext& ctx, Rng& rng, const std::string& id, const std::string& entity,
               int comp) {
    Species s;
    s.id = id;
    s.entity = entity;
    s.compartment = comp;
    s.kind = SpeciesKind::Hidden;
    s.init_lower = ctx.init_lower();
    s.init_upper = ctx.init_upper();
    s.initial = rng.log_uniform(s.init_lower, s.init_upper);
    return m.add_species(s);
}

// A new hidden species with a fresh entity name H<k> in compartment `comp`.
int new_hidden(Model& m, const MutationContext& ctx, Rng& rng, int comp) {
    std::set<std::string> entities;
    for (const auto& s : m.species) entities.insert(s.entity);
    int k = 1;
    while (entities.count("H" + std::to_string(k))) ++k;
    std::string entity = "H" + std::to_string(k);
    return add_hidden(m, ctx, rng, entity + "_" + m.compartments()[static_cast<size_t>(comp)].name, entity, comp);
}

std::vector<ParamValue> random_values(const ProcessEntry& e, Rng& rng, double span = 0) {
    std::vector<ParamValue> v;
    for (const auto& p : e.params) {
        double lo = p.lower, hi = p.upper;
        if (span > 0 && p.value_given && p.value > 0) {
            lo = std::max(lo, p.value * std::pow(10.0, -span));
            hi = std::min(hi, p.value * std::pow(10.0, span));
            if (!(hi >= lo)) lo = p.lower, hi = p.upper;
        }
        v.push_back({rng.log_uniform(lo, hi), p.lower, p.upper});
    }
    return v;
}

bool within_limits(const Model& m, const MutationSettings& s) {
    return static_cast<int>(m.reactions.size()) <= s.max_reactions && hidden_count(m) <= s.max_hidden;
}

// True if the last reaction duplicates the signature of another.
bool last_is_duplicate(const Model& m) {
    if (m.reactions.size() < 2) return false;
    const std::string sig = reaction_signature(m, m.reactions.back());
    for (size_t j = 0; j + 1 < m.reactions.size(); ++j)
        if (reaction_signature(m, m.reactions[j]) == sig) return true;
    return false;
}

bool add_curated(Model& m, const MutationContext& ctx, Rng& rng, int must) {
    std::vector<const ProcessEntry*> pool;
    for (const ProcessEntry* e : ctx.curated) {
        if (must < 0) {
            pool.push_back(e);
            continue;
        }
        for (const auto& s : e->species)
            if (s.name == m.species[static_cast<size_t>(must)].id) {
                pool.push_back(e);
                break;
            }
    }
    if (pool.empty()) return false;
    const ProcessEntry& e = *pool[static_cast<size_t>(rng.index(pool.size()))];
    std::vector<int> slots;
    for (const auto& s : e.species) {
        int idx = m.find_species(s.name);
        if (idx < 0) {
            int comp = 0;
            for (size_t c = 0; c < m.compartments().size(); ++c)
                if (m.compartments()[c].name == s.compartment) comp = static_cast<int>(c);
            std::string entity = ends_with(s.name, "_" + s.compartment)
                                     ? s.name.substr(0, s.name.size() - s.compartment.size() - 1)
                                     : s.name;
            idx = add_hidden(m, ctx, rng, s.name, entity, comp);
            if (!s.identity.empty()) m.species[static_cast<size_t>(idx)].identity = s.identity;
        }
        slots.push_back(idx);
    }
    std::vector<Stoich> consumed, produced;
    for (const auto& c : e.consumed) consumed.push_back({slots[static_cast<size_t>(c.slot)], c.coeff});
    for (const auto& c : e.produced) produced.push_back({slots[static_cast<size_t>(c.slot)], c.coeff});
    std::vector<ParamValue> values;
    for (const auto& p : e.params) values.push_back({p.value, p.lower, p.upper});
    int j = m.add_reaction(next_reaction_id(m), e.id, e.rate, slots, consumed, produced, values);
    m.reactions[static_cast<size_t>(j)].source = e.source;
    return !last_is_duplicate(m);
}

bool add_anonymous(Model& m, const MutationContext& ctx, Rng& rng, int must) {
    if (ctx.anonymous.empty()) return false;
    const ProcessEntry& e = *ctx.anonymous[static_cast<size_t>(rng.index(ctx.anonymous.size()))];
    const size_t n = e.species.size();
    const int ncomp = static_cast<int>(m.compartments().size());
    int comp = must >= 0 ? m.species[static_cast<size_t>(must)].compartment : rng.index(static_cast<size_t>(ncomp));
    std::vector<int> bind(n, -1);
    if (must >= 0) {
        if (n == 0) return false;
        bind[static_cast<size_t>(rng.index(n))] = must;
    }
    for (size_t k = 0; k < n; ++k) {
        if (bind[k] >= 0) continue;
        std::vector<int> candidates;
        for (size_t s = 0; s < m.species.size(); ++s)
            if (m.species[s].compartment == comp && std::find(bind.begin(), bind.end(), static_cast<int>(s)) == bind.end())
                candidates.push_back(static_cast<int>(s));
        if (candidates.empty() || rng.chance(ctx.settings().new_hidden_prob))
            bind[k] = new_hidden(m, ctx, rng, comp);
        else
            bind[k] = candidates[static_cast<size_t>(rng.index(candidates.size()))];
    }
    std::vector<Stoich> consumed, produced;
    for (const auto& c : e.consumed) consumed.push_back({bind[static_cast<size_t>(c.slot)], c.coeff});
    for (const auto& c : e.produced) produced.push_back({bind[static_cast<size_t>(c.slot)], c.coeff});
    m.add_reaction(next_reaction_id(m), e.id, e.rate, bind, consumed, produced, random_values(e, rng, ctx.settings().new_param_span));
    return !last_is_duplicate(m);
}

bool op_add_reaction(Model& m, const MutationContext& ctx, Rng& rng, int must) {
    if (static_cast<int>(m.reactions.size()) >= ctx.settings().max_reactions) return false;
    bool curated = !ctx.curated.empty() && (ctx.anonymous.empty() || rng.chance(ctx.settings().curated_fraction));
    if (curated) return add_curated(m, ctx, rng, must) || (must >= 0 && add_anonymous(m, ctx, rng, must));
    return add_anonymous(m, ctx, rng, must);
}

bool op_remove_reaction(Model& m, Rng& rng) {
    if (m.reactions.empty()) return false;
    m.remove_reaction(rng.index(m.reactions.size()));
    return true;
}

bool op_change_ratelaw(Model& m, const MutationContext& ctx, Rng& rng) {
    std::vector<int> candidates;
    for (size_t j = 0; j < m.reactions.size(); ++j) {
        const ProcessEntry* e = ctx.entry(m.reactions[j].origin);
        if (!e || std::find(ctx.anonymous.begin(), ctx.anonymous.end(), e) == ctx.anonymous.end()) continue;
        for (const ProcessEntry* alt : ctx.anonymous)
            if (alt != e && roles(*alt) == roles(m.reactions[j])) {
                candidates.push_back(static_cast<int>(j));
                break;
            }
    }
    if (candidates.empty()) return false;
    const int j = candidates[static_cast<size_t>(rng.index(candidates.size()))];
    const Reaction r = m.reactions[static_cast<size_t>(j)];
    std::vector<const ProcessEntry*> alts;
    for (const ProcessEntry* alt : ctx.anonymous)
        if (alt->id != r.origin && roles(*alt) == roles(r)) alts.push_back(alt);
    const ProcessEntry& e = *alts[static_cast<size_t>(rng.index(alts.size()))];
    // Keep the bindings role by role.
    std::vector<int> slots(e.species.size(), -1);
    std::vector<Stoich> consumed, produced;
    for (size_t i = 0; i < e.consumed.size(); ++i) {
        slots[static_cast<size_t>(e.consumed[i].slot)] = r.consumed[i].species;
        consumed.push_back({r.consumed[i].species, e.consumed[i].coeff});
    }
    for (size_t i = 0; i < e.produced.size(); ++i) {
        slots[static_cast<size_t>(e.produced[i].slot)] = r.produced[i].species;
        produced.push_back({r.produced[i].species, e.produced[i].coeff});
    }
    for (size_t i = 0; i < e.influencing.size(); ++i) slots[static_cast<size_t>(e.influencing[i])] = r.influencing[i];
    if (std::find(slots.begin(), slots.end(), -1) != slots.end()) return false;
    m.replace_rate(j, e.id, e.rate, slots, consumed, produced, random_values(e, rng, ctx.settings().new_param_span));
    // The new rate law must not duplicate another reaction.
    const std::string sig = reaction_signature(m, m.reactions[static_cast<size_t>(j)]);
    for (size_t k = 0; k < m.reactions.size(); ++k)
        if (static_cast<int>(k) != j && reaction_signature(m, m.reactions[k]) == sig) return false;
    return true;
}

bool op_add_regulator(Model& m, const MutationContext& ctx, Rng& rng) {
    if (m.reactions.empty() || ctx.modifiers.empty()) return false;
    const int j = rng.index(m.reactions.size());
    const ProcessEntry& e = *ctx.modifiers[static_cast<size_t>(rng.index(ctx.modifiers.size()))];
    const int comp = reaction_compartment(m, m.reactions[static_cast<size_t>(j)]);
    std::vector<int> candidates;
    for (size_t s = 0; s < m.species.size(); ++s) {
        if (m.species[s].compartment != comp) continue;
        bool taken = false;
        for (const auto& x : m.reactions[static_cast<size_t>(j)].multipliers)
            taken = taken || (x.species == static_cast<int>(s) && x.type == e.multiplier);
        if (!taken) candidates.push_back(static_cast<int>(s));
    }
    if (candidates.empty()) return false;
    const int s = candidates[static_cast<size_t>(rng.index(candidates.size()))];
    m.add_multiplier(j, e.multiplier, e.id, e.rate, s, random_values(e, rng, ctx.settings().new_param_span));
    return true;
}

bool op_remove_regulator(Model& m, Rng& rng) {
    std::vector<std::pair<int, int>> all;
    for (size_t j = 0; j < m.reactions.size(); ++j)
        for (size_t k = 0; k < m.reactions[j].multipliers.size(); ++k)
            all.push_back({static_cast<int>(j), static_cast<int>(k)});
    if (all.empty()) return false;
    const auto [j, k] = all[static_cast<size_t>(rng.index(all.size()))];
    m.remove_multiplier(j, k);
    return true;
}

bool op_add_transport(Model& m, const MutationContext& ctx, Rng& rng) {
    const size_t ncomp = m.compartments().size();
    if (ctx.transport.empty() || ncomp < 2 || m.species.empty()) return false;
    if (static_cast<int>(m.reactions.size()) >= ctx.settings().max_reactions) return false;
    const int s = rng.index(m.species.size());
    int c2 = rng.index(ncomp - 1);
    if (c2 >= m.species[static_cast<size_t>(s)].compartment) ++c2;
    const std::string entity = m.species[static_cast<size_t>(s)].entity;
    const std::string target = entity + "_" + m.compartments()[static_cast<size_t>(c2)].name;
    int t = m.find_species(target);
    if (t < 0) t = add_hidden(m, ctx, rng, target, entity, c2);
    if (m.species[static_cast<size_t>(t)].compartment != c2) return false;  // id clash with another compartment
    const ProcessEntry& e = *ctx.transport[static_cast<size_t>(rng.index(ctx.transport.size()))];
    std::vector<int> slots(2);
    slots[static_cast<size_t>(e.consumed[0].slot)] = s;
    slots[static_cast<size_t>(e.produced[0].slot)] = t;
    m.add_reaction(next_reaction_id(m), e.id, e.rate, slots, {{s, e.consumed[0].coeff}}, {{t, e.produced[0].coeff}},
                   random_values(e, rng, ctx.settings().new_param_span));
    return !last_is_duplicate(m);
}

// Moves one role of an anonymous (non-transport) reaction to another species of the same compartment, or to a new
// hidden species; template and parameter values stay.
bool op_rebind(Model& m, const MutationContext& ctx, Rng& rng) {
    std::vector<int> candidates;
    for (size_t j = 0; j < m.reactions.size(); ++j) {
        const ProcessEntry* e = ctx.entry(m.reactions[j].origin);
        if (e && std::find(ctx.anonymous.begin(), ctx.anonymous.end(), e) != ctx.anonymous.end() &&
            !m.reactions[j].slots.empty())
            candidates.push_back(static_cast<int>(j));
    }
    if (candidates.empty()) return false;
    const int j = candidates[static_cast<size_t>(rng.index(candidates.size()))];
    const Reaction r = m.reactions[static_cast<size_t>(j)];
    const size_t k = static_cast<size_t>(rng.index(r.slots.size()));
    const int old = r.slots[k];
    const int comp = m.species[static_cast<size_t>(old)].compartment;
    std::vector<int> pool;
    for (size_t s = 0; s < m.species.size(); ++s)
        if (m.species[s].compartment == comp && std::find(r.slots.begin(), r.slots.end(), static_cast<int>(s)) == r.slots.end())
            pool.push_back(static_cast<int>(s));
    int nw;
    if (pool.empty() || rng.chance(ctx.settings().new_hidden_prob))
        nw = new_hidden(m, ctx, rng, comp);
    else
        nw = pool[static_cast<size_t>(rng.index(pool.size()))];
    auto map = [&](int s) { return s == old ? nw : s; };
    std::vector<int> slots;
    for (int s : r.slots) slots.push_back(map(s));
    std::vector<Stoich> consumed, produced;
    for (const auto& c : r.consumed) consumed.push_back({map(c.species), c.coeff});
    for (const auto& c : r.produced) produced.push_back({map(c.species), c.coeff});
    std::vector<ParamValue> values;
    for (int p : r.params)
        values.push_back({m.param_values[static_cast<size_t>(p)], m.params[static_cast<size_t>(p)].lower,
                          m.params[static_cast<size_t>(p)].upper});
    m.replace_rate(j, r.origin, r.rate, slots, consumed, produced, values);
    return true;
}

}  // namespace

namespace {

// Per species: whether its connected subnetwork contains an observed species. A reaction links every species it
// involves: consumed, produced, species that appear only in its rate law (catalysts, modifiers) and the species of
// its regulators.
std::vector<char> anchored_species(const Model& m) {
    const size_t n = m.species.size();
    std::vector<size_t> parent(n);
    for (size_t i = 0; i < n; ++i) parent[i] = i;
    auto find = [&](size_t x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };
    for (const auto& r : m.reactions) {
        std::vector<int> touched(r.slots.begin(), r.slots.end());
        for (const auto& c : r.consumed) touched.push_back(c.species);
        for (const auto& c : r.produced) touched.push_back(c.species);
        for (const auto& x : r.multipliers) touched.push_back(x.species);
        for (size_t k = 1; k < touched.size(); ++k)
            parent[find(static_cast<size_t>(touched[k]))] = find(static_cast<size_t>(touched[0]));
    }
    std::vector<char> root(n, 0);
    for (size_t i = 0; i < n; ++i)
        if (m.species[i].kind == SpeciesKind::Observed) root[find(i)] = 1;
    std::vector<char> out(n);
    for (size_t i = 0; i < n; ++i) out[i] = root[find(i)];
    return out;
}

}  // namespace

int unanchored_species(const Model& m) {
    int count = 0;
    for (char a : anchored_species(m)) count += a ? 0 : 1;
    return count;
}

int prune_unanchored(Model& m) {
    const std::vector<char> anchored = anchored_species(m);
    int removed = 0;
    for (int j = static_cast<int>(m.reactions.size()) - 1; j >= 0; --j) {
        // A reaction lies within one subnetwork, so its first species tells which.
        const Reaction& r = m.reactions[static_cast<size_t>(j)];
        const int s = !r.consumed.empty() ? r.consumed[0].species
                      : !r.produced.empty() ? r.produced[0].species
                      : !r.slots.empty()    ? r.slots[0]
                                            : -1;
        if (s >= 0 && !anchored[static_cast<size_t>(s)]) {
            m.remove_reaction(j);
            ++removed;
        }
    }
    m.remove_unused();
    m.rebuild();
    return removed;
}

MutationContext::MutationContext(const ProcessLibrary& lib, std::shared_ptr<const std::vector<Compartment>> compartments,
                                 std::vector<std::string> observed, double init_lower, double init_upper,
                                 MutationSettings settings)
    : lib_(&lib), compartments_(std::move(compartments)), observed_(std::move(observed)), init_lower_(init_lower),
      init_upper_(init_upper), settings_(settings) {
    if (!compartments_ || compartments_->empty()) throw std::invalid_argument("no compartments are defined");
    if (!(init_lower_ > 0) || !(init_upper_ >= init_lower_)) throw std::invalid_argument("bad initial-value range");
    for (const auto& id : observed_) {
        std::string entity;
        int c;
        if (!place(id, entity, c))
            throw std::invalid_argument("observed species '" + id + "' doesn't end in _<compartment> for any compartment");
    }
    for (const auto& e : lib.entries()) {
        switch (e.kind) {
            case ProcessKind::Curated: {
                bool ok = true;
                for (const auto& s : e.species) {
                    bool found = false;
                    for (const auto& c : *compartments_) found = found || c.name == s.compartment;
                    ok = ok && found;
                }
                if (ok) curated.push_back(&e);
                break;
            }
            case ProcessKind::Anonymous:
                (is_transport(e) ? transport : anonymous).push_back(&e);
                break;
            case ProcessKind::Modifier: modifiers.push_back(&e); break;
        }
    }
}

const ProcessEntry* MutationContext::entry(const std::string& id) const { return lib_->find(id); }

bool MutationContext::place(const std::string& id, std::string& entity, int& compartment) const {
    for (size_t c = 0; c < compartments_->size(); ++c)
        if (ends_with(id, "_" + (*compartments_)[c].name)) {
            entity = id.substr(0, id.size() - (*compartments_)[c].name.size() - 1);
            compartment = static_cast<int>(c);
            return true;
        }
    if (compartments_->size() == 1) {
        entity = id;
        compartment = 0;
        return true;
    }
    return false;
}

Model MutationContext::empty_model() const {
    Model m(compartments_);
    for (const auto& id : observed_) {
        Species s;
        s.id = id;
        place(id, s.entity, s.compartment);
        s.kind = SpeciesKind::Observed;
        s.init_lower = init_lower_;
        s.init_upper = init_upper_;
        s.initial = std::sqrt(init_lower_ * init_upper_);
        m.add_species(s);
    }
    m.rebuild();
    return m;
}

int hidden_count(const Model& m) {
    return static_cast<int>(std::count_if(m.species.begin(), m.species.end(),
                                          [](const Species& s) { return s.kind == SpeciesKind::Hidden; }));
}

bool apply_operator(Model& m, Operator op, const MutationContext& ctx, Rng& rng, int must) {
    Model c = m;  // work on a copy: a failed operator leaves the model unchanged
    bool ok = false;
    switch (op) {
        case Operator::AddReaction: ok = op_add_reaction(c, ctx, rng, must); break;
        case Operator::RemoveReaction: ok = op_remove_reaction(c, rng); break;
        case Operator::ChangeRateLaw: ok = op_change_ratelaw(c, ctx, rng); break;
        case Operator::AddRegulator: ok = op_add_regulator(c, ctx, rng); break;
        case Operator::RemoveRegulator: ok = op_remove_regulator(c, rng); break;
        case Operator::AddTransport: ok = op_add_transport(c, ctx, rng); break;
        case Operator::Rebind: ok = op_rebind(c, ctx, rng); break;
        case Operator::Parameters: mutate_parameters(c, ctx, rng); ok = true; break;
    }
    if (!ok) return false;
    c.remove_unused();
    if (!within_limits(c, ctx.settings())) return false;
    // No two reactions may share a signature (removing a regulator can make two equal, for example).
    std::set<std::string> sigs;
    for (const auto& r : c.reactions)
        if (!sigs.insert(reaction_signature(c, r)).second) return false;
    // No free-floating subnetworks (discussed with Lucian Smith, 2026-12): a part of the network with no observed
    // species can't affect any prediction, so a change that leaves one is rejected. Seeds are pruned of such parts
    // in prepare_seed, so every model starts without them.
    if (ctx.settings().require_connected && unanchored_species(c) > 0) return false;
    c.rebuild();
    m = std::move(c);
    return true;
}

void mutate_parameters(Model& m, const MutationContext& ctx, Rng& rng) {
    const double p = ctx.settings().per_param_prob, s = ctx.settings().param_scale;
    auto step = [&](double& v, double lo, double hi) {
        if (!rng.chance(p)) return;
        v *= std::exp(s * rng.normal());
        v = std::min(std::max(v, lo), hi);
    };
    for (size_t i = 0; i < m.params.size(); ++i) step(m.param_values[i], m.params[i].lower, m.params[i].upper);
    for (auto& sp : m.species)
        if (sp.kind == SpeciesKind::Hidden || !ctx.settings().observed_from_data)
            step(sp.initial, sp.init_lower, sp.init_upper);
}

Operator mutate(Model& m, const MutationContext& ctx, Rng& rng) {
    if (rng.chance(ctx.settings().structural_prob)) {
        std::vector<double> w(ctx.settings().weights, ctx.settings().weights + 7);
        for (int attempt = 0; attempt < 20; ++attempt) {
            int k = rng.weighted(w);
            if (k < 0) break;
            Operator op = static_cast<Operator>(k);
            if (apply_operator(m, op, ctx, rng)) return op;
        }
    }
    mutate_parameters(m, ctx, rng);
    m.rebuild();
    return Operator::Parameters;
}

Model random_model(const MutationContext& ctx, Rng& rng) {
    Model m = ctx.empty_model();
    auto covered = [&](int s) {
        for (const auto& r : m.reactions) {
            for (const auto& st : r.consumed) if (st.species == s) return true;
            for (const auto& st : r.produced) if (st.species == s) return true;
            for (int x : r.influencing) if (x == s) return true;
        }
        return false;
    };
    // Covering the observed species comes first and may take more than init.reactions reactions; init.reactions
    // is then only the number to fill up to. A species that can't be covered is an error, not skipped: it would sit
    // at a constant value in every model of the run.
    for (const auto& id : ctx.observed()) {
        const int s = m.find_species(id);
        bool ok = covered(s);
        for (int attempt = 0; attempt < 50 && !ok; ++attempt) ok = apply_operator(m, Operator::AddReaction, ctx, rng, s);
        if (ok) continue;
        if (static_cast<int>(m.reactions.size()) >= ctx.settings().max_reactions)
            throw std::invalid_argument("random initialization: observed species '" + id +
                                        "' is in no reaction: putting every observed species in a reaction takes "
                                        "more than network.max_reactions (" +
                                        std::to_string(ctx.settings().max_reactions) + ") reactions");
        throw std::invalid_argument("random initialization: observed species '" + id +
                                    "' is in no reaction: no process from the library could be added with it in 50 "
                                    "attempts (does the library have a process for its compartment?)");
    }
    for (int failures = 0; static_cast<int>(m.reactions.size()) < ctx.settings().init_reactions && failures < 50;)
        if (!apply_operator(m, Operator::AddReaction, ctx, rng)) ++failures;
    m.rebuild();
    return m;
}

Model prepare_seed(const Model& seed, const MutationContext& ctx) {
    Model m = seed;
    m.set_compartments(ctx.compartments());
    const auto& obs = ctx.observed();
    for (auto& s : m.species) {
        bool listed = std::find(obs.begin(), obs.end(), s.id) != obs.end();
        s.kind = listed ? SpeciesKind::Observed : SpeciesKind::Hidden;
        bool evolvable = !listed || !ctx.settings().observed_from_data;
        if (evolvable && !(s.init_lower > 0 && s.init_lower <= s.initial && s.initial <= s.init_upper)) {
            // The seed gave no usable range: use the context's, keeping the value inside it.
            s.init_lower = ctx.init_lower();
            s.init_upper = ctx.init_upper();
            s.initial = std::min(std::max(s.initial, s.init_lower), s.init_upper);
        }
    }
    for (const auto& id : obs)
        if (m.find_species(id) < 0) {
            Species s;
            s.id = id;
            if (!ctx.place(id, s.entity, s.compartment))
                throw std::invalid_argument("observed species '" + id + "' has no compartment");
            s.kind = SpeciesKind::Observed;
            s.init_lower = ctx.init_lower();
            s.init_upper = ctx.init_upper();
            s.initial = std::sqrt(s.init_lower * s.init_upper);
            m.add_species(s);
        }
    m.remove_unused();
    m.rebuild();
    if (ctx.settings().require_connected) prune_unanchored(m);
    std::string why = validate_model(m, ctx);
    if (!why.empty()) throw std::invalid_argument("seed model: " + why);
    return m;
}

std::string validate_model(const Model& m, const MutationContext& ctx) {
    const auto& s = ctx.settings();
    if (m.compartments_ptr() != ctx.compartments()) return "compartments differ from the handle's";
    std::set<std::string> ids;
    for (const auto& sp : m.species) {
        if (!ids.insert(sp.id).second) return "species '" + sp.id + "' appears twice";
        if (sp.compartment < 0 || sp.compartment >= static_cast<int>(m.compartments().size()))
            return "species '" + sp.id + "' has no compartment";
        if (!std::isfinite(sp.initial) || sp.initial < 0) return "species '" + sp.id + "' has a bad initial value";
        bool evolvable = sp.kind == SpeciesKind::Hidden || !s.observed_from_data;
        if (evolvable && (sp.initial < sp.init_lower || sp.initial > sp.init_upper))
            return "initial value of '" + sp.id + "' is outside its bounds";
        bool listed = std::find(ctx.observed().begin(), ctx.observed().end(), sp.id) != ctx.observed().end();
        if (listed != (sp.kind == SpeciesKind::Observed)) return "species '" + sp.id + "' has the wrong kind";
    }
    for (const auto& id : ctx.observed())
        if (m.find_species(id) < 0) return "observed species '" + id + "' is missing";
    if (m.param_values.size() != m.params.size()) return "parameter values and parameters differ in size";
    std::set<std::string> pnames;
    for (size_t i = 0; i < m.params.size(); ++i) {
        if (!pnames.insert(m.params[i].name).second) return "parameter '" + m.params[i].name + "' appears twice";
        if (!(m.params[i].lower > 0) || m.param_values[i] < m.params[i].lower || m.param_values[i] > m.params[i].upper)
            return "parameter '" + m.params[i].name + "' is outside its bounds";
    }
    std::vector<int> param_uses(m.params.size(), 0), species_uses(m.species.size(), 0);
    std::set<std::string> rids;
    const int ns = static_cast<int>(m.species.size()), np = static_cast<int>(m.params.size());
    for (const auto& r : m.reactions) {
        if (!rids.insert(r.id).second) return "reaction '" + r.id + "' appears twice";
        if (r.consumed.empty() && r.produced.empty()) return "reaction '" + r.id + "' does nothing";
        if (r.slots.size() != r.rate.species_names().size()) return "reaction '" + r.id + "' slot count";
        if (r.params.size() != r.rate.param_names().size()) return "reaction '" + r.id + "' parameter count";
        for (int x : r.slots) {
            if (x < 0 || x >= ns) return "reaction '" + r.id + "' binds a bad species";
            ++species_uses[static_cast<size_t>(x)];
        }
        for (const auto& st : r.consumed) {
            if (st.species < 0 || st.species >= ns) return "reaction '" + r.id + "' consumes a bad species";
            ++species_uses[static_cast<size_t>(st.species)];
        }
        for (const auto& st : r.produced) {
            if (st.species < 0 || st.species >= ns) return "reaction '" + r.id + "' produces a bad species";
            ++species_uses[static_cast<size_t>(st.species)];
        }
        for (size_t k = 0; k < r.params.size(); ++k) {
            int p = r.params[k];
            if (p < 0 || p >= np) return "reaction '" + r.id + "' has a bad parameter";
            if (m.params[static_cast<size_t>(p)].name != r.id + "_" + r.rate.param_names()[k])
                return "parameter '" + m.params[static_cast<size_t>(p)].name + "' is misnamed";
            ++param_uses[static_cast<size_t>(p)];
        }
        for (size_t k = 0; k < r.multipliers.size(); ++k) {
            const auto& x = r.multipliers[k];
            if (x.species < 0 || x.species >= ns) return "multiplier of '" + r.id + "' has a bad species";
            ++species_uses[static_cast<size_t>(x.species)];
            if (x.params.size() != x.expr.param_names().size()) return "multiplier of '" + r.id + "' parameter count";
            for (size_t q = 0; q < x.params.size(); ++q) {
                int p = x.params[q];
                if (p < 0 || p >= np) return "multiplier of '" + r.id + "' has a bad parameter";
                std::string want = r.id + "_m" + std::to_string(k + 1) + "_" + x.expr.param_names()[q];
                if (m.params[static_cast<size_t>(p)].name != want)
                    return "parameter '" + m.params[static_cast<size_t>(p)].name + "' should be '" + want + "'";
                ++param_uses[static_cast<size_t>(p)];
            }
        }
    }
    for (size_t i = 0; i < m.params.size(); ++i)
        if (param_uses[i] != 1) return "parameter '" + m.params[i].name + "' is used " + std::to_string(param_uses[i]) + " times";
    for (size_t i = 0; i < m.species.size(); ++i)
        if (m.species[i].kind == SpeciesKind::Hidden && species_uses[i] == 0)
            return "hidden species '" + m.species[i].id + "' is unused";
    if (static_cast<int>(m.reactions.size()) > s.max_reactions) return "too many reactions";
    if (hidden_count(m) > s.max_hidden) return "too many hidden species";
    if (m.rate_programs.size() != m.reactions.size() || m.species_volume.size() != m.species.size())
        return "model was not rebuilt";
    {
        std::set<std::string> sigs;
        for (const auto& r : m.reactions)
            if (!sigs.insert(reaction_signature(m, r)).second) return "two reactions have the same signature";
    }
    return "";
}

}  // namespace ensgen
