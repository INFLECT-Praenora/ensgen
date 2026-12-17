#include "export.hpp"

#include "ensgen.h"
#include "version.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <sstream>

namespace ensgen {

namespace {

std::string num(double v) { return format_number(v); }

std::vector<std::string> species_ids(const Model& m) {
    std::vector<std::string> v;
    for (const auto& s : m.species) v.push_back(s.id);
    return v;
}

// Whether a reaction's rate law carries an explicit volume factor in the export.
bool needs_volume_factor(const Model& m, const Reaction& r) {
    int s0 = !r.consumed.empty() ? r.consumed[0].species : r.produced[0].species;
    int c = m.species[s0].compartment;
    if (m.compartments()[c].volume != 1.0) return true;
    auto other = [&](const std::vector<Stoich>& v) {
        return std::any_of(v.begin(), v.end(), [&](const Stoich& st) { return m.species[st.species].compartment != c; });
    };
    return other(r.consumed) || other(r.produced);
}

int reaction_compartment(const Model& m, const Reaction& r) {
    int s0 = !r.consumed.empty() ? r.consumed[0].species : r.produced[0].species;
    return m.species[s0].compartment;
}

std::string side(const Model& m, const std::vector<Stoich>& v) {
    std::string out;
    for (const auto& st : v) {
        if (!out.empty()) out += " + ";
        if (st.coeff != 1) out += num(st.coeff) + " ";
        out += m.species[st.species].id;
    }
    return out;
}

std::string rate_text(const Model& m, const Reaction& r) {
    std::vector<std::string> sp;
    for (int s : r.slots) sp.push_back(m.species[s].id);
    std::vector<std::string> pa;
    for (int p : r.params) pa.push_back(m.params[p].name);
    std::string base = r.rate.to_string(sp, pa);
    bool factor = needs_volume_factor(m, r);
    if (!factor && r.multipliers.empty()) return base;
    std::string out;
    if (factor) out = m.compartments()[reaction_compartment(m, r)].name + "*";
    out += "(" + base + ")";
    for (const auto& x : r.multipliers) {
        std::vector<std::string> mp;
        for (int p : x.params) mp.push_back(m.params[p].name);
        out += "*(" + x.expr.to_string({m.species[x.species].id}, mp) + ")";
    }
    return out;
}

}  // namespace

std::string export_antimony(const Model& m, const ExportInfo& info) {
    std::ostringstream o;
    o << "// EnsGen " << kVersion << " model export\n";
    std::vector<std::string> fields;
    auto field = [&](const char* name, const std::string& v) {
        if (!v.empty()) fields.push_back(std::string(name) + " " + v);
    };
    field("process library", info.library_hash);
    field("rng.seed", info.seed);
    field("slot", info.slot);
    field("attempt", info.attempt);
    field("data version", info.data_version);
    field("fitness", info.fitness);
    field("simulate from t =", info.start_time);
    if (!fields.empty()) {
        o << "//";
        for (size_t i = 0; i < fields.size(); ++i) o << (i ? "; " : " ") << fields[i];
        o << "\n";
    }
    o << "model ensgen_model\n";

    o << "\n  // Compartments\n";
    for (const auto& c : m.compartments()) o << "  compartment " << c.name << " = " << num(c.volume) << "\n";

    o << "\n  // Species: concentrations. @species <entity> <observed|hidden> <initial-value bounds>\n";
    for (const auto& s : m.species) {
        o << "  species " << s.id << " in " << m.compartments()[s.compartment].name << " = " << num(s.initial)
          << "  // @species " << s.entity << " " << (s.kind == SpeciesKind::Observed ? "observed" : "hidden") << " "
          << num(s.init_lower) << " " << num(s.init_upper) << "\n";
        if (!s.identity.empty()) o << "  " << s.id << " identity \"" << s.identity << "\"\n";
    }

    o << "\n  // Reactions: rate laws in amount per time (compartment volume x concentration rate)\n";
    for (const auto& r : m.reactions) {
        o << "  // @reaction " << r.origin << "\n";
        if (!r.source.empty()) o << "  // @source " << r.source << "\n";
        for (const auto& x : r.multipliers)
            o << "  // @multiplier " << multiplier_name(x.type) << " " << x.origin << " " << m.species[x.species].id
              << "\n";
        o << "  " << r.id << ": " << side(m, r.consumed) << (r.consumed.empty() ? "=> " : " => ")
          << side(m, r.produced) << "; " << rate_text(m, r) << "\n";
    }

    o << "\n  // Parameters. @bounds <lower> <upper>\n";
    for (size_t i = 0; i < m.params.size(); ++i)
        o << "  " << m.params[i].name << " = " << num(m.param_values[i]) << "  // @bounds " << num(m.params[i].lower)
          << " " << num(m.params[i].upper) << "\n";
    o << "end\n";
    return o.str();
}

// ---------------------------------------------------------------------------------------------------------------
// Reader

namespace {

struct Error {
    int line;
    std::string message;
};

std::string trim(const std::string& s) {
    const char* ws = " \t\r\n";
    auto b = s.find_first_not_of(ws);
    if (b == std::string::npos) return "";
    return s.substr(b, s.find_last_not_of(ws) - b + 1);
}

bool is_ident(const std::string& s) {
    if (s.empty() || !(std::isalpha(static_cast<unsigned char>(s[0])) || s[0] == '_')) return false;
    return std::all_of(s.begin(), s.end(), [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; });
}

double number(const std::string& s, int line, const std::string& what) {
    char* end = nullptr;
    double v = std::strtod(s.c_str(), &end);
    if (s.empty() || *end != '\0' || !std::isfinite(v)) throw Error{line, what + ": '" + s + "' is not a number"};
    return v;
}

std::vector<std::string> words(const std::string& s) {
    std::istringstream in(s);
    std::vector<std::string> out;
    for (std::string w; in >> w;) out.push_back(w);
    return out;
}

struct RawSpecies {
    int line;
    Species s;
    std::string compartment;
};
struct RawMult {
    MultiplierType type;
    std::string origin, species;
};
struct RawReaction {
    int line;
    std::string id, origin, source;
    std::vector<RawMult> mults;
    std::vector<std::pair<std::string, double>> lhs, rhs;
    std::string rate;
};
struct RawParam {
    int line;
    double value, lower, upper;
};

std::vector<std::pair<std::string, double>> parse_side(const std::string& text, int line) {
    std::vector<std::pair<std::string, double>> out;
    std::string s = trim(text);
    if (s.empty()) return out;
    std::stringstream ss(s);
    std::string term;
    while (std::getline(ss, term, '+')) {
        auto w = words(term);
        if (w.size() == 1 && is_ident(w[0])) out.push_back({w[0], 1.0});
        else if (w.size() == 2 && is_ident(w[1])) out.push_back({w[1], number(w[0], line, "stoichiometry")});
        else throw Error{line, "bad reaction term '" + trim(term) + "'"};
    }
    return out;
}

// Peels `node = left * right` into (left, right).
bool split_product(const std::shared_ptr<const Node>& n, std::shared_ptr<const Node>& left,
                   std::shared_ptr<const Node>& right) {
    if (n->kind != Node::Kind::Binary || n->op != '*') return false;
    left = n->args[0];
    right = n->args[1];
    return true;
}

}  // namespace

Status import_antimony(const std::string& text, const std::string& source, Model& out) {
    try {
        std::vector<Compartment> comps;
        std::vector<RawSpecies> species;
        std::map<std::string, std::pair<int, std::string>> identities;
        std::vector<RawReaction> reactions;
        std::map<std::string, RawParam> params;
        std::vector<std::string> param_order;
        RawReaction pending;  // directives collected for the next reaction
        bool have_pending = false, in_model = false, ended = false;

        std::istringstream in(text);
        std::string raw;
        int line = 0;
        while (std::getline(in, raw)) {
            ++line;
            std::string t = trim(raw);
            if (t.empty()) continue;
            if (t.compare(0, 2, "//") == 0) {
                auto w = words(t.substr(2));
                if (w.empty() || w[0][0] != '@') continue;  // plain comment
                if (!in_model) throw Error{line, w[0] + " outside the model"};
                if (w[0] == "@reaction" && w.size() == 2) {
                    if (have_pending) throw Error{line, "@reaction without a reaction after it"};
                    pending = RawReaction{};
                    pending.origin = w[1];
                    have_pending = true;
                } else if (w[0] == "@source" && w.size() >= 2 && have_pending) {
                    pending.source = trim(trim(t.substr(2)).substr(7));
                } else if (w[0] == "@multiplier" && w.size() == 4 && have_pending) {
                    MultiplierType type;
                    if (w[1] == "lin") type = MultiplierType::Linear;
                    else if (w[1] == "act") type = MultiplierType::Activation;
                    else if (w[1] == "inh") type = MultiplierType::Inhibition;
                    else throw Error{line, "unknown multiplier type '" + w[1] + "' (lin, act or inh)"};
                    pending.mults.push_back({type, w[2], w[3]});
                } else {
                    throw Error{line, "unexpected directive '" + trim(t.substr(2)) + "'"};
                }
                continue;
            }
            if (ended) throw Error{line, "text after 'end'"};
            // A trailing comment holds @species or @bounds.
            std::string stmt = t, tail;
            size_t cpos = t.find("//");
            if (cpos != std::string::npos && t.find('"') == std::string::npos) {
                stmt = trim(t.substr(0, cpos));
                tail = trim(t.substr(cpos + 2));
            }
            auto w = words(stmt);
            if (!in_model) {
                if (w.size() == 2 && w[0] == "model") {
                    in_model = true;
                    continue;
                }
                throw Error{line, "expected 'model <name>'"};
            }
            if (w.size() == 1 && w[0] == "end") {
                if (have_pending) throw Error{line, "@reaction without a reaction after it"};
                ended = true;
                continue;
            }
            if (!w.empty() && w[0] == "compartment") {
                if (w.size() != 4 || w[2] != "=" || !is_ident(w[1])) throw Error{line, "expected 'compartment <name> = <volume>'"};
                double v = number(w[3], line, "volume");
                if (!(v > 0)) throw Error{line, "compartment volume must be positive"};
                for (const auto& c : comps)
                    if (c.name == w[1]) throw Error{line, "compartment '" + w[1] + "' defined twice"};
                comps.push_back({w[1], v});
                continue;
            }
            if (!w.empty() && w[0] == "species") {
                if (w.size() != 6 || w[2] != "in" || w[4] != "=" || !is_ident(w[1]))
                    throw Error{line, "expected 'species <id> in <compartment> = <value>'"};
                auto tw = words(tail);
                if (tw.size() != 5 || tw[0] != "@species" || (tw[2] != "observed" && tw[2] != "hidden"))
                    throw Error{line, "species needs '// @species <entity> <observed|hidden> <lower> <upper>'"};
                RawSpecies rs;
                rs.line = line;
                rs.s.id = w[1];
                rs.s.entity = tw[1];
                rs.s.kind = tw[2] == "observed" ? SpeciesKind::Observed : SpeciesKind::Hidden;
                rs.s.initial = number(w[5], line, "initial value");
                rs.s.init_lower = number(tw[3], line, "lower bound");
                rs.s.init_upper = number(tw[4], line, "upper bound");
                rs.compartment = w[3];
                species.push_back(rs);
                continue;
            }
            if (w.size() >= 3 && w[1] == "identity") {
                std::string rest = trim(stmt.substr(stmt.find("identity") + 8));
                if (rest.size() < 2 || rest.front() != '"' || rest.back() != '"')
                    throw Error{line, "expected '<species> identity \"uri\"'"};
                identities[w[0]] = {line, rest.substr(1, rest.size() - 2)};
                continue;
            }
            size_t colon = stmt.find(':');
            if (colon != std::string::npos && is_ident(trim(stmt.substr(0, colon)))) {
                if (!have_pending) throw Error{line, "reaction without a '// @reaction <origin>' line before it"};
                RawReaction r = pending;
                have_pending = false;
                r.line = line;
                r.id = trim(stmt.substr(0, colon));
                std::string body = stmt.substr(colon + 1);
                size_t semi = body.find(';');
                size_t arrow = body.find("=>");
                if (semi == std::string::npos || arrow == std::string::npos || arrow > semi)
                    throw Error{line, "expected '<id>: <reactants> => <products>; <rate>'"};
                r.lhs = parse_side(body.substr(0, arrow), line);
                r.rhs = parse_side(body.substr(arrow + 2, semi - arrow - 2), line);
                r.rate = trim(body.substr(semi + 1));
                reactions.push_back(r);
                continue;
            }
            if (w.size() == 3 && w[1] == "=" && is_ident(w[0])) {
                auto tw = words(tail);
                if (tw.size() != 3 || tw[0] != "@bounds")
                    throw Error{line, "parameter needs '// @bounds <lower> <upper>'"};
                if (params.count(w[0])) throw Error{line, "parameter '" + w[0] + "' assigned twice"};
                params[w[0]] = {line, number(w[2], line, "value"), number(tw[1], line, "lower bound"),
                                number(tw[2], line, "upper bound")};
                param_order.push_back(w[0]);
                continue;
            }
            throw Error{line, "unsupported statement '" + stmt + "'"};
        }
        if (!in_model) throw Error{std::max(line, 1), "no 'model' found"};
        if (!ended) throw Error{line, "missing 'end'"};

        // Build the model.
        Model m(std::make_shared<const std::vector<Compartment>>(comps));
        for (auto& rs : species) {
            auto it = std::find_if(comps.begin(), comps.end(), [&](const Compartment& c) { return c.name == rs.compartment; });
            if (it == comps.end()) throw Error{rs.line, "unknown compartment '" + rs.compartment + "'"};
            rs.s.compartment = static_cast<int>(it - comps.begin());
            if (m.find_species(rs.s.id) >= 0) throw Error{rs.line, "species '" + rs.s.id + "' defined twice"};
            m.add_species(rs.s);
        }
        for (const auto& [id, v] : identities) {
            int s = m.find_species(id);
            if (s < 0) throw Error{v.first, "identity for unknown species '" + id + "'"};
            m.species[s].identity = v.second;
        }
        const auto all_species = species_ids(m);
        std::map<std::string, bool> used;

        for (const auto& r : reactions) {
            auto sp_index = [&](const std::string& id) {
                int s = m.find_species(id);
                if (s < 0) throw Error{r.line, "unknown species '" + id + "'"};
                return s;
            };
            std::vector<Stoich> consumed, produced;
            for (const auto& [id, c] : r.lhs) consumed.push_back({sp_index(id), c});
            for (const auto& [id, c] : r.rhs) produced.push_back({sp_index(id), c});
            if (consumed.empty() && produced.empty()) throw Error{r.line, "reaction consumes and produces nothing"};

            Expression full;
            ParseError pe;
            if (!Expression::parse_collecting_params(r.rate, all_species, full, pe))
                throw Error{r.line, "rate law, column " + std::to_string(pe.column) + ": " + pe.message};
            const auto& full_params = full.param_names();

            // Peel multipliers (rightmost factors), then the volume factor, leaving the base rate.
            std::vector<std::shared_ptr<const Node>> mult_nodes(r.mults.size());
            std::shared_ptr<const Node> node = full.tree(), left, right;
            for (size_t k = r.mults.size(); k-- > 0;) {
                if (!split_product(node, left, right))
                    throw Error{r.line, "rate law doesn't have the form of an EnsGen export (multiplier " +
                                            std::to_string(k + 1) + ")"};
                mult_nodes[k] = right;
                node = left;
            }
            // Same rule as the writer: the first consumed (else produced) species gives the compartment.
            int s0 = !consumed.empty() ? consumed[0].species : produced[0].species;
            int rc = m.species[s0].compartment;
            bool factor = comps[rc].volume != 1.0;
            for (const auto& st : consumed) factor = factor || m.species[st.species].compartment != rc;
            for (const auto& st : produced) factor = factor || m.species[st.species].compartment != rc;
            if (factor) {
                if (!split_product(node, left, right) || left->kind != Node::Kind::Param ||
                    full_params[left->index] != comps[rc].name)
                    throw Error{r.line, "rate law must start with the volume factor '" + comps[rc].name + "*'"};
                node = right;
            }

            auto local_params = [&](const std::shared_ptr<const Node>& n, const std::string& prefix,
                                    std::vector<std::string>& local, std::vector<ParamValue>& values) {
                // Collect parameter names in order of first use and strip the owner prefix.
                Expression e;
                ParseError pe2;
                std::string txt = node_to_string(*n, all_species, full_params);
                Expression::parse_collecting_params(txt, all_species, e, pe2);
                for (const auto& name : e.param_names()) {
                    if (name.compare(0, prefix.size(), prefix) != 0 || name.size() == prefix.size())
                        throw Error{r.line, "parameter '" + name + "' should be named " + prefix + "<name>"};
                    auto p = params.find(name);
                    if (p == params.end()) throw Error{r.line, "parameter '" + name + "' has no value"};
                    used[name] = true;
                    local.push_back(name.substr(prefix.size()));
                    values.push_back({p->second.value, p->second.lower, p->second.upper});
                }
                return e;
            };

            // Base rate: slots are the participants, then other species in order of first use.
            std::vector<std::string> base_local;
            std::vector<ParamValue> base_values;
            Expression base_all = local_params(node, r.id + "_", base_local, base_values);
            std::vector<int> slots;
            auto add_slot = [&](int s) {
                if (std::find(slots.begin(), slots.end(), s) == slots.end()) slots.push_back(s);
            };
            for (const auto& st : consumed) add_slot(st.species);
            for (const auto& st : produced) add_slot(st.species);
            for (const auto& ins : base_all.program().code)
                if (ins.op == Op::Species) add_slot(static_cast<int>(ins.arg));
            std::vector<std::string> slot_names;
            for (int s : slots) slot_names.push_back(all_species[s]);
            Expression base;
            if (!Expression::parse(base_all.to_string(all_species, base_local), slot_names, base_local, base, pe))
                throw Error{r.line, "rate law: " + pe.message};
            int ri = m.add_reaction(r.id, r.origin, base, slots, consumed, produced, base_values);
            m.reactions[ri].source = r.source;

            for (size_t k = 0; k < r.mults.size(); ++k) {
                const RawMult& rm = r.mults[k];
                int s = m.find_species(rm.species);
                if (s < 0) throw Error{r.line, "multiplier species '" + rm.species + "' is unknown"};
                std::vector<std::string> local;
                std::vector<ParamValue> values;
                Expression mall = local_params(mult_nodes[k], r.id + "_m" + std::to_string(k + 1) + "_", local, values);
                for (const auto& ins : mall.program().code)
                    if (ins.op == Op::Species && static_cast<int>(ins.arg) != s)
                        throw Error{r.line, "multiplier " + std::to_string(k + 1) + " uses species other than '" +
                                                rm.species + "'"};
                Expression mx;
                if (!Expression::parse(mall.to_string(all_species, local), {rm.species}, local, mx, pe))
                    throw Error{r.line, "multiplier: " + pe.message};
                m.add_multiplier(ri, rm.type, rm.origin, mx, s, values);
            }
        }
        for (const auto& name : param_order)
            if (!used.count(name)) throw Error{params[name].line, "parameter '" + name + "' is not used by any reaction"};
        // Keep the file's parameter order: export writes params in model order, which add_reaction rebuilds.
        m.rebuild();
        out = std::move(m);
    } catch (const Error& e) {
        return Status::Error(ENS_ERR_PARSE, source + ":" + std::to_string(e.line) + ": " + e.message);
    } catch (const std::invalid_argument& e) {
        return Status::Error(ENS_ERR_PARSE, source + ": " + e.what());
    }
    return Status::Ok();
}

}  // namespace ensgen
