#include "model.hpp"

#include <algorithm>
#include <iterator>
#include <map>
#include <stdexcept>

namespace ensgen {

const char* multiplier_name(MultiplierType t) {
    switch (t) {
        case MultiplierType::Linear: return "lin";
        case MultiplierType::Activation: return "act";
        case MultiplierType::Inhibition: return "inh";
    }
    return "?";
}

void Model::set_compartments(std::shared_ptr<const std::vector<Compartment>> c) {
    const auto& a = compartments();
    if (!c || c->size() != a.size())
        throw std::invalid_argument("the model has " + std::to_string(a.size()) + " compartments, the handle " +
                                    std::to_string(c ? c->size() : 0));
    for (size_t i = 0; i < a.size(); ++i)
        if ((*c)[i].name != a[i].name || (*c)[i].volume != a[i].volume)
            throw std::invalid_argument("compartment " + std::to_string(i + 1) + " of the model ('" + a[i].name +
                                        "') differs from the handle's ('" + (*c)[i].name + "') in name or volume");
    compartments_ = std::move(c);
}

int Model::find_species(const std::string& id) const {
    for (size_t i = 0; i < species.size(); ++i)
        if (species[i].id == id) return static_cast<int>(i);
    return -1;
}

int Model::find_param(const std::string& name) const {
    for (size_t i = 0; i < params.size(); ++i)
        if (params[i].name == name) return static_cast<int>(i);
    return -1;
}

int Model::find_reaction(const std::string& id) const {
    for (size_t i = 0; i < reactions.size(); ++i)
        if (reactions[i].id == id) return static_cast<int>(i);
    return -1;
}

int Model::add_species(const Species& s) {
    if (find_species(s.id) >= 0) throw std::invalid_argument("species '" + s.id + "' already exists");
    if (s.compartment < 0 || s.compartment >= static_cast<int>(compartments().size()))
        throw std::invalid_argument("species '" + s.id + "': no compartment " + std::to_string(s.compartment));
    species.push_back(s);
    return static_cast<int>(species.size()) - 1;
}

namespace {

void check_species(const Model& m, int s, const std::string& where) {
    if (s < 0 || s >= static_cast<int>(m.species.size()))
        throw std::invalid_argument(where + ": species index " + std::to_string(s) + " out of range");
}

std::vector<int> add_params(Model& m, const std::string& prefix, const Expression& e,
                            const std::vector<ParamValue>& values) {
    const auto& names = e.param_names();
    if (values.size() != names.size())
        throw std::invalid_argument(prefix + ": expression has " + std::to_string(names.size()) +
                                    " parameters but " + std::to_string(values.size()) + " values were given");
    for (const auto& n : names)  // check all names first, so a failure adds nothing
        if (m.find_param(prefix + "_" + n) >= 0)
            throw std::invalid_argument("parameter '" + prefix + "_" + n + "' already exists");
    std::vector<int> idx;
    for (size_t i = 0; i < names.size(); ++i) {
        std::string name = prefix + "_" + names[i];
        m.params.push_back({name, values[i].lower, values[i].upper});
        m.param_values.push_back(values[i].value);
        idx.push_back(static_cast<int>(m.params.size()) - 1);
    }
    return idx;
}

}  // namespace

int Model::add_reaction(const std::string& id, const std::string& origin, const Expression& rate,
                        const std::vector<int>& slots, const std::vector<Stoich>& consumed,
                        const std::vector<Stoich>& produced, const std::vector<ParamValue>& values) {
    if (find_reaction(id) >= 0) throw std::invalid_argument("reaction '" + id + "' already exists");
    if (slots.size() != rate.species_names().size())
        throw std::invalid_argument("reaction '" + id + "': rate law has " +
                                    std::to_string(rate.species_names().size()) + " species but " +
                                    std::to_string(slots.size()) + " are bound");
    if (consumed.empty() && produced.empty())
        throw std::invalid_argument("reaction '" + id + "' consumes and produces nothing");
    for (int s : slots) check_species(*this, s, "reaction '" + id + "'");
    for (const auto& st : consumed) check_species(*this, st.species, "reaction '" + id + "'");
    for (const auto& st : produced) check_species(*this, st.species, "reaction '" + id + "'");

    Reaction r;
    r.id = id;
    r.origin = origin;
    r.consumed = consumed;
    r.produced = produced;
    r.rate = rate;
    r.slots = slots;
    auto in = [](const std::vector<Stoich>& v, int s) {
        return std::any_of(v.begin(), v.end(), [s](const Stoich& x) { return x.species == s; });
    };
    for (int s : slots)
        if (!in(consumed, s) && !in(produced, s) &&
            std::find(r.influencing.begin(), r.influencing.end(), s) == r.influencing.end())
            r.influencing.push_back(s);
    r.params = add_params(*this, id, rate, values);
    reactions.push_back(std::move(r));
    return static_cast<int>(reactions.size()) - 1;
}

void Model::add_multiplier(int reaction, MultiplierType type, const std::string& origin, const Expression& expr,
                           int sp, const std::vector<ParamValue>& values) {
    if (reaction < 0 || reaction >= static_cast<int>(reactions.size()))
        throw std::invalid_argument("reaction index " + std::to_string(reaction) + " out of range");
    if (expr.species_names().size() != 1)
        throw std::invalid_argument("a multiplier expression must have exactly one species");
    check_species(*this, sp, "multiplier");
    Reaction& r = reactions[reaction];
    Multiplier m;
    m.type = type;
    m.origin = origin;
    m.species = sp;
    m.expr = expr;
    m.params = add_params(*this, r.id + "_m" + std::to_string(r.multipliers.size() + 1), expr, values);
    r.multipliers.push_back(std::move(m));
}

void Model::replace_rate(int reaction, const std::string& origin, const Expression& rate, const std::vector<int>& slots,
                         const std::vector<Stoich>& consumed, const std::vector<Stoich>& produced,
                         const std::vector<ParamValue>& values) {
    if (reaction < 0 || reaction >= static_cast<int>(reactions.size()))
        throw std::invalid_argument("reaction index " + std::to_string(reaction) + " out of range");
    if (slots.size() != rate.species_names().size())
        throw std::invalid_argument("replace_rate: slot count doesn't match the rate law");
    for (int s : slots) check_species(*this, s, "replace_rate");
    Reaction& r = reactions[reaction];
    r.params.clear();  // the old parameters become unused
    r.origin = origin;
    r.source.clear();
    r.rate = rate;
    r.slots = slots;
    r.consumed = consumed;
    r.produced = produced;
    auto in = [](const std::vector<Stoich>& v, int s) {
        return std::any_of(v.begin(), v.end(), [s](const Stoich& x) { return x.species == s; });
    };
    r.influencing.clear();
    for (int s : slots)
        if (!in(consumed, s) && !in(produced, s) &&
            std::find(r.influencing.begin(), r.influencing.end(), s) == r.influencing.end())
            r.influencing.push_back(s);
    // Drop the old parameters (species stay: the reaction still uses its slots), then add the new ones.
    // remove_unused may renumber species, so map the reaction's slots back through it.
    remove_unused();
    Reaction& r2 = reactions[reaction];
    r2.params = add_params(*this, r2.id, r2.rate, values);
}

void Model::remove_multiplier(int reaction, int k) {
    if (reaction < 0 || reaction >= static_cast<int>(reactions.size()))
        throw std::invalid_argument("reaction index " + std::to_string(reaction) + " out of range");
    Reaction& r = reactions[reaction];
    if (k < 0 || k >= static_cast<int>(r.multipliers.size()))
        throw std::invalid_argument("multiplier index " + std::to_string(k) + " out of range");
    r.multipliers.erase(r.multipliers.begin() + k);
    // Renumber: multiplier i's parameters are <id>_m<i+1>_<name>.
    for (size_t i = static_cast<size_t>(k); i < r.multipliers.size(); ++i) {
        const std::string from = r.id + "_m" + std::to_string(i + 2) + "_";
        const std::string to = r.id + "_m" + std::to_string(i + 1) + "_";
        for (int p : r.multipliers[i].params)
            if (params[p].name.compare(0, from.size(), from) == 0) params[p].name = to + params[p].name.substr(from.size());
    }
    remove_unused();
}

void Model::remove_reaction(int reaction) {
    if (reaction < 0 || reaction >= static_cast<int>(reactions.size()))
        throw std::invalid_argument("reaction index " + std::to_string(reaction) + " out of range");
    reactions.erase(reactions.begin() + reaction);
    remove_unused();
}

void Model::remove_unused() {
    // Parameters: keep those referenced by a reaction or multiplier.
    std::vector<int> pmap(params.size(), -1);
    std::vector<bool> pused(params.size(), false);
    std::vector<bool> sused(species.size(), false);
    for (const auto& r : reactions) {
        for (int p : r.params) pused[p] = true;
        for (int s : r.slots) sused[s] = true;
        for (const auto& st : r.consumed) sused[st.species] = true;
        for (const auto& st : r.produced) sused[st.species] = true;
        for (const auto& m : r.multipliers) {
            for (int p : m.params) pused[p] = true;
            sused[m.species] = true;
        }
    }
    std::vector<Parameter> np;
    std::vector<double> nv;
    for (size_t i = 0; i < params.size(); ++i)
        if (pused[i]) {
            pmap[i] = static_cast<int>(np.size());
            np.push_back(params[i]);
            nv.push_back(param_values[i]);
        }
    // Species: observed species always stay; hidden species only while a reaction uses them.
    std::vector<int> smap(species.size(), -1);
    std::vector<Species> ns;
    for (size_t i = 0; i < species.size(); ++i)
        if (sused[i] || species[i].kind == SpeciesKind::Observed) {
            smap[i] = static_cast<int>(ns.size());
            ns.push_back(species[i]);
        }
    for (auto& r : reactions) {
        for (int& p : r.params) p = pmap[p];
        for (int& s : r.slots) s = smap[s];
        for (int& s : r.influencing) s = smap[s];
        for (auto& st : r.consumed) st.species = smap[st.species];
        for (auto& st : r.produced) st.species = smap[st.species];
        for (auto& m : r.multipliers) {
            for (int& p : m.params) p = pmap[p];
            m.species = smap[m.species];
        }
    }
    params = std::move(np);
    param_values = std::move(nv);
    species = std::move(ns);
}

void Model::rebuild() {
    rate_programs.clear();
    multiplier_programs.clear();
    multiplier_start.assign(1, 0);
    stoich.clear();
    stoich_start.assign(1, 0);
    reaction_volume.clear();
    stack_size_ = 1;
    const auto& comps = compartments();
    species_volume.resize(species.size());
    for (size_t i = 0; i < species.size(); ++i) species_volume[i] = comps.at(species[i].compartment).volume;

    for (const auto& r : reactions) {
        rate_programs.push_back(r.rate.program().remap(r.slots, r.params));
        stack_size_ = std::max<size_t>(stack_size_, r.rate.program().max_stack);
        for (const auto& m : r.multipliers) {
            multiplier_programs.push_back(m.expr.program().remap({m.species}, m.params));
            stack_size_ = std::max<size_t>(stack_size_, m.expr.program().max_stack);
        }
        multiplier_start.push_back(static_cast<int>(multiplier_programs.size()));

        // Net stoichiometry: a species both consumed and produced (a catalyst) nets out.
        std::map<int, double> net;
        for (const auto& st : r.consumed) net[st.species] -= st.coeff;
        for (const auto& st : r.produced) net[st.species] += st.coeff;
        for (const auto& [s, c] : net)
            if (c != 0) stoich.push_back({s, c});
        stoich_start.push_back(static_cast<int>(stoich.size()));

        // Rate convention (spec section 5): the compartment of the first consumed species, or of the first
        // produced species when nothing is consumed.
        int s0 = !r.consumed.empty() ? r.consumed[0].species : r.produced[0].species;
        reaction_volume.push_back(species_volume[s0]);
    }
}

void Model::eval_rates(const double* conc, double* rates, double* stack) const {
    const double* p = param_values.data();
    for (size_t j = 0; j < rate_programs.size(); ++j) {
        double r = rate_programs[j].eval(conc, p, stack);
        for (int k = multiplier_start[j]; k < multiplier_start[j + 1]; ++k)
            r *= multiplier_programs[k].eval(conc, p, stack);
        rates[j] = r;
    }
}

std::string reaction_signature(const Model& m, const Reaction& r) {
    auto sid = [&](int s) { return m.species.at(s).id; };
    auto list = [&](const std::vector<Stoich>& v) {
        std::string out;
        for (const auto& st : v) {
            if (!out.empty()) out += ',';
            out += sid(st.species);
            if (st.coeff != 1) out += '*' + std::to_string(st.coeff);
        }
        return out;
    };
    std::string s = r.origin + "{c:" + list(r.consumed) + ";p:" + list(r.produced) + ";i:";
    for (size_t i = 0; i < r.influencing.size(); ++i) s += (i ? "," : "") + sid(r.influencing[i]);
    s += "}";
    std::vector<std::string> mult;
    for (const auto& x : r.multipliers) mult.push_back(std::string(multiplier_name(x.type)) + ":" + sid(x.species));
    std::sort(mult.begin(), mult.end());
    mult.erase(std::unique(mult.begin(), mult.end()), mult.end());
    for (const auto& x : mult) s += "[" + x + "]";
    return s;
}

std::vector<std::string> signature(const Model& m) {
    std::vector<std::string> out;
    for (const auto& r : m.reactions) out.push_back(reaction_signature(m, r));
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

double signature_distance(const std::vector<std::string>& a, const std::vector<std::string>& b) {
    size_t n = std::max(a.size(), b.size());
    if (n == 0) return 0;
    std::vector<std::string> diff;
    std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(diff));
    return static_cast<double>(diff.size()) / static_cast<double>(n);
}

}  // namespace ensgen
