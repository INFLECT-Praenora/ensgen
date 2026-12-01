#include "library.hpp"

#include "ensgen.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

namespace ensgen {

const char* process_kind_name(ProcessKind k) {
    switch (k) {
        case ProcessKind::Curated: return "curated";
        case ProcessKind::Anonymous: return "anonymous";
        case ProcessKind::Modifier: return "modifier";
    }
    return "?";
}

namespace {

// Thrown inside the parser; turned into a Status with "source:line: message".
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

bool parse_number(const std::string& s, double& out) {
    if (s.empty()) return false;
    for (char c : s)
        if (!(std::isdigit(static_cast<unsigned char>(c)) || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E'))
            return false;
    char* end = nullptr;
    double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || !std::isfinite(v)) return false;
    out = v;
    return true;
}

std::string fmt(double v) {
    std::ostringstream os;
    os << v;
    return os.str();
}

// Removes a trailing `// comment` that is outside double quotes (identity URIs contain "//").
std::string strip_comment(const std::string& s) {
    bool quoted = false;
    for (size_t i = 0; i + 1 < s.size(); ++i) {
        if (s[i] == '"') quoted = !quoted;
        if (!quoted && s[i] == '/' && s[i + 1] == '/') return s.substr(0, i);
    }
    return s;
}

// Splits on ';' outside double quotes.
std::vector<std::string> split_statements(const std::string& s) {
    std::vector<std::string> out;
    std::string cur;
    bool quoted = false;
    for (char c : s) {
        if (c == '"') quoted = !quoted;
        if (c == ';' && !quoted) {
            out.push_back(cur);
            cur.clear();
        } else {
            cur += c;
        }
    }
    out.push_back(cur);
    return out;
}

struct Term {
    std::string name;
    double coeff;
};

struct RawReaction {
    int line = 0;
    int rate_column = 0;  // 1-based column of the rate text in the line
    std::vector<Term> lhs, rhs;
    bool reversible = false;
    std::string rate;
};

struct Assignment {
    int line;
    double value;
};

struct Bounds {
    int line;
    double lower, upper;
};

struct RawEntry {
    std::string id;
    int line = 0;
    bool has_kind = false;
    ProcessKind kind = ProcessKind::Curated;
    std::string source;
    bool has_reaction = false;
    RawReaction reaction;
    std::map<std::string, Assignment> values;
    std::vector<std::string> value_order;
    std::map<std::string, Bounds> bounds;
    std::map<std::string, std::pair<int, std::string>> placement;  // species -> (line, compartment)
    std::map<std::string, std::pair<int, std::string>> identity;   // species -> (line, uri)
};

std::vector<Term> parse_side(const std::string& side, int line) {
    std::vector<Term> out;
    std::string s = trim(side);
    if (s.empty()) return out;
    std::stringstream ss(s);
    std::string term;
    while (std::getline(ss, term, '+')) {
        std::string t = trim(term);
        if (t.empty()) throw Error{line, "empty term in reaction"};
        double coeff = 1;
        size_t i = 0;
        while (i < t.size() && (std::isdigit(static_cast<unsigned char>(t[i])) || t[i] == '.')) ++i;
        if (i > 0) {
            if (!parse_number(t.substr(0, i), coeff) || coeff <= 0)
                throw Error{line, "bad stoichiometry '" + t.substr(0, i) + "'"};
            t = trim(t.substr(i));
        }
        if (!is_ident(t)) throw Error{line, "'" + trim(term) + "' is not a species"};
        auto it = std::find_if(out.begin(), out.end(), [&](const Term& x) { return x.name == t; });
        if (it != out.end())
            it->coeff += coeff;
        else
            out.push_back({t, coeff});
    }
    return out;
}

// `J: A + 2 B => C; rate` or `J: A -> B; rate`.
RawReaction parse_reaction(const std::string& line_text, size_t colon, int line) {
    RawReaction r;
    r.line = line;
    std::string body = line_text.substr(colon + 1);
    size_t semi = body.find(';');
    if (semi == std::string::npos) throw Error{line, "reaction has no rate law (expected '; rate')"};
    std::string eq = body.substr(0, semi);
    size_t arrow = eq.find("=>");
    if (arrow == std::string::npos) {
        arrow = eq.find("->");
        if (arrow == std::string::npos) throw Error{line, "reaction has no '=>' or '->'"};
        r.reversible = true;
    }
    r.lhs = parse_side(eq.substr(0, arrow), line);
    r.rhs = parse_side(eq.substr(arrow + 2), line);
    std::string rate = body.substr(semi + 1);
    // Allow one trailing ';' (Antimony style).
    std::string t = trim(rate);
    if (!t.empty() && t.back() == ';') rate = rate.substr(0, rate.rfind(';'));
    if (trim(rate).empty()) throw Error{line, "empty rate law"};
    if (rate.find(';') != std::string::npos) throw Error{line, "only one statement may follow a reaction's rate law"};
    size_t lead = rate.find_first_not_of(" \t");
    r.rate_column = static_cast<int>(colon + 1 + semi + 1 + lead) + 1;
    r.rate = rate.substr(lead);
    return r;
}

void parse_statement(const std::string& stmt, int line, RawEntry& e) {
    std::string s = trim(stmt);
    if (s.empty()) return;
    // name = number
    size_t eq = s.find('=');
    if (eq != std::string::npos) {
        std::string name = trim(s.substr(0, eq));
        std::string value = trim(s.substr(eq + 1));
        if (!is_ident(name)) throw Error{line, "unsupported statement '" + s + "'"};
        double v;
        if (!parse_number(value, v)) throw Error{line, "value of '" + name + "' must be a number, not '" + value + "'"};
        if (e.values.count(name)) throw Error{line, "'" + name + "' is assigned twice"};
        e.values[name] = {line, v};
        e.value_order.push_back(name);
        return;
    }
    std::istringstream in(s);
    std::string name, word;
    in >> name >> word;
    if (is_ident(name) && word == "in") {
        std::string comp, extra;
        in >> comp >> extra;
        if (!is_ident(comp) || !extra.empty()) throw Error{line, "expected 'species in compartment'"};
        if (e.placement.count(name)) throw Error{line, "'" + name + "' is placed twice"};
        e.placement[name] = {line, comp};
        return;
    }
    if (is_ident(name) && word == "identity") {
        std::string rest = trim(s.substr(s.find("identity") + 8));
        if (rest.size() < 2 || rest.front() != '"' || rest.back() != '"' ||
            rest.find('"', 1) != rest.size() - 1)
            throw Error{line, "expected 'species identity \"uri\"'"};
        if (e.identity.count(name)) throw Error{line, "'" + name + "' has two identities"};
        e.identity[name] = {line, rest.substr(1, rest.size() - 2)};
        return;
    }
    throw Error{line, "unsupported statement '" + s + "'"};
}

void parse_directive(const std::string& text, int line, RawEntry* e, std::vector<RawEntry>& entries) {
    std::istringstream in(text);
    std::string tag;
    in >> tag;
    std::vector<std::string> args;
    for (std::string a; in >> a;) args.push_back(a);
    if (tag == "@process") {
        if (args.size() != 1 || !is_ident(args[0])) throw Error{line, "expected '// @process <id>'"};
        RawEntry ne;
        ne.id = args[0];
        ne.line = line;
        entries.push_back(std::move(ne));
        return;
    }
    if (!e) throw Error{line, tag + " before the first '// @process'"};
    if (tag == "@kind") {
        if (args.size() != 1) throw Error{line, "expected '// @kind curated|anonymous|modifier'"};
        if (e->has_kind) throw Error{line, "entry '" + e->id + "' has two @kind lines"};
        if (args[0] == "curated") e->kind = ProcessKind::Curated;
        else if (args[0] == "anonymous") e->kind = ProcessKind::Anonymous;
        else if (args[0] == "modifier") e->kind = ProcessKind::Modifier;
        else throw Error{line, "unknown kind '" + args[0] + "' (curated, anonymous or modifier)"};
        e->has_kind = true;
        return;
    }
    if (tag == "@source") {
        if (args.empty()) throw Error{line, "expected '// @source <provenance>'"};
        if (!e->source.empty()) throw Error{line, "entry '" + e->id + "' has two @source lines"};
        e->source = trim(text.substr(text.find("@source") + 7));
        return;
    }
    if (tag == "@bounds") {
        double lo, hi;
        if (args.size() != 3 || !is_ident(args[0]) || !parse_number(args[1], lo) || !parse_number(args[2], hi))
            throw Error{line, "expected '// @bounds <parameter> <lower> <upper>'"};
        if (!(lo > 0) || !(hi >= lo))
            throw Error{line, "bounds of '" + args[0] + "' must satisfy 0 < lower <= upper (they are used on a log scale)"};
        if (e->bounds.count(args[0])) throw Error{line, "'" + args[0] + "' has two @bounds lines"};
        e->bounds[args[0]] = {line, lo, hi};
        return;
    }
    throw Error{line, "unknown directive '" + tag + "'"};
}

MultiplierType classify_modifier(const ProcessEntry& p) {
    if (p.rate.tree()->kind == Node::Kind::Species) return MultiplierType::Linear;
    std::vector<double> par;
    for (const auto& q : p.params) par.push_back(q.value);
    std::vector<double> stack(p.rate.program().max_stack + 1);
    double lo = 1e-9, hi = 1e9;
    double flo = p.rate.program().eval(&lo, par.data(), stack.data());
    double fhi = p.rate.program().eval(&hi, par.data(), stack.data());
    if (!(std::isfinite(flo) && std::isfinite(fhi)) || flo == fhi)
        throw Error{p.line, "modifier '" + p.id + "' does not change with its species, so it is neither an "
                                                  "activation nor an inhibition"};
    return fhi > flo ? MultiplierType::Activation : MultiplierType::Inhibition;
}

ProcessEntry finish(const RawEntry& e, const std::string& source) {
    ProcessEntry p;
    p.id = e.id;
    p.file = source;
    p.line = e.line;
    p.source = e.source;
    if (!e.has_kind) throw Error{e.line, "entry '" + e.id + "' has no '// @kind' line"};
    p.kind = e.kind;
    if (!e.has_reaction) throw Error{e.line, "entry '" + e.id + "' has no reaction"};
    const RawReaction& r = e.reaction;
    p.reversible = r.reversible;
    const bool curated = p.kind == ProcessKind::Curated;
    const bool modifier = p.kind == ProcessKind::Modifier;

    if (modifier && (!r.lhs.empty() || !r.rhs.empty()))
        throw Error{r.line, "a modifier entry is written 'J: => ; expression' (no reactants or products)"};
    if (!modifier && r.lhs.empty() && r.rhs.empty()) throw Error{r.line, "reaction consumes and produces nothing"};
    if (!curated && !e.placement.empty())
        throw Error{e.placement.begin()->second.first, "compartment placement is only allowed in curated entries"};
    if (!curated && !e.identity.empty())
        throw Error{e.identity.begin()->second.first, "identity annotations are only allowed in curated entries"};

    // Species slots: consumed, produced, then the rest of the rate law in order of first use.
    std::vector<std::string> names;
    auto slot_of = [&](const std::string& n) {
        auto it = std::find(names.begin(), names.end(), n);
        if (it != names.end()) return static_cast<int>(it - names.begin());
        names.push_back(n);
        return static_cast<int>(names.size()) - 1;
    };
    for (const auto& t : r.lhs) p.consumed.push_back({slot_of(t.name), t.coeff});
    for (const auto& t : r.rhs) p.produced.push_back({slot_of(t.name), t.coeff});
    const size_t n_participants = names.size();

    Expression first;
    ParseError perr;
    auto rate_error = [&](const ParseError& pe) {
        return Error{r.line, "column " + std::to_string(r.rate_column + pe.column - 1) + ": " + pe.message};
    };
    if (!Expression::parse_collecting_params(r.rate, names, first, perr)) throw rate_error(perr);

    std::vector<std::string> params;
    for (const auto& n : first.param_names()) {
        bool is_param = e.values.count(n) || e.bounds.count(n);
        bool placed = e.placement.count(n) > 0;
        if (is_param && placed) throw Error{e.placement.at(n).first, "'" + n + "' is both a species and a parameter"};
        if (is_param) {
            params.push_back(n);
        } else if (placed || !curated) {
            slot_of(n);  // influencing species (curated) or placeholder (anonymous, modifier)
        } else {
            throw Error{r.line, "'" + n + "' in the rate law has no value and is not placed in a compartment"};
        }
    }
    for (size_t i = n_participants; i < names.size(); ++i) p.influencing.push_back(static_cast<int>(i));
    if (modifier && names.size() != 1)
        throw Error{r.line, "a modifier expression must use exactly one species, not " + std::to_string(names.size())};

    if (!Expression::parse(r.rate, names, params, p.rate, perr)) throw rate_error(perr);

    // Every value and bound must belong to a parameter of the rate law.
    for (const auto& n : e.value_order)
        if (std::find(params.begin(), params.end(), n) == params.end()) {
            int ln = e.values.at(n).line;
            if (std::find(names.begin(), names.end(), n) != names.end())
                throw Error{ln, "'" + n + "' is a species; species initial values don't belong in a library entry"};
            throw Error{ln, "parameter '" + n + "' is not used in the rate law"};
        }
    for (const auto& [n, b] : e.bounds)
        if (std::find(params.begin(), params.end(), n) == params.end())
            throw Error{b.line, "@bounds for '" + n + "', which is not a parameter of the rate law"};

    for (const auto& n : params) {
        ProcessParam q;
        q.name = n;
        auto v = e.values.find(n);
        auto b = e.bounds.find(n);
        if (b != e.bounds.end()) {
            q.lower = b->second.lower;
            q.upper = b->second.upper;
        } else if (curated) {
            // Default bounds of a curated parameter: value / 100 to value * 100 (spec section 5).
            if (v->second.value <= 0)
                throw Error{v->second.line, "parameter '" + n + "' = " + fmt(v->second.value) +
                                                " needs a '// @bounds' line (default bounds need a positive value)"};
            q.lower = v->second.value / 100;
            q.upper = v->second.value * 100;
        } else {
            throw Error{e.line, "parameter '" + n + "' has no '// @bounds' line (required in " +
                                    process_kind_name(p.kind) + " entries)"};
        }
        if (v != e.values.end()) {
            q.value = v->second.value;
            q.value_given = true;
            if (q.value < q.lower || q.value > q.upper)
                throw Error{v->second.line, "parameter '" + n + "' = " + fmt(q.value) + " is outside its bounds " +
                                                fmt(q.lower) + " to " + fmt(q.upper)};
        } else if (curated) {
            throw Error{e.line, "parameter '" + n + "' has no value"};
        } else {
            q.value = std::sqrt(q.lower * q.upper);  // placeholder; mutation draws log-uniform within bounds
        }
        p.params.push_back(q);
    }

    // Species of a curated entry: every one placed in a compartment, no placement left unused.
    for (const auto& n : names) {
        ProcessSpecies s;
        s.name = n;
        if (curated) {
            auto pl = e.placement.find(n);
            if (pl == e.placement.end()) throw Error{r.line, "species '" + n + "' is not placed in a compartment ('" + n + " in <compartment>')"};
            s.compartment = pl->second.second;
            auto id = e.identity.find(n);
            if (id != e.identity.end()) s.identity = id->second.second;
        }
        p.species.push_back(s);
    }
    for (const auto& [n, pl] : e.placement)
        if (std::find(names.begin(), names.end(), n) == names.end())
            throw Error{pl.first, "'" + n + "' is placed in a compartment but not used by the reaction"};
    for (const auto& [n, id] : e.identity)
        if (std::find(names.begin(), names.end(), n) == names.end())
            throw Error{id.first, "identity for '" + n + "', which is not a species of the reaction"};

    if (modifier) p.multiplier = classify_modifier(p);
    return p;
}

}  // namespace

Status ProcessLibrary::load_text(const std::string& text, const std::string& source) {
    std::vector<RawEntry> raw;
    try {
        std::istringstream in(text);
        std::string line;
        int lineno = 0;
        while (std::getline(in, line)) {
            ++lineno;
            if (lineno == 1 && line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
            std::string t = trim(line);
            if (t.empty()) continue;
            RawEntry* cur = raw.empty() ? nullptr : &raw.back();
            if (t.compare(0, 2, "//") == 0) {
                std::string rest = trim(t.substr(2));
                if (!rest.empty() && rest[0] == '@') parse_directive(rest, lineno, cur, raw);
                continue;  // other comment lines explain entries; they are allowed anywhere
            }
            std::string stmt = trim(strip_comment(line));
            if (stmt.empty()) continue;
            if (!cur) throw Error{lineno, "statement before the first '// @process' line"};
            // A reaction starts with a label and a colon and has an arrow or a rate law: `J: X => Y; k*X`.
            size_t colon = stmt.find(':');
            bool reaction_like = stmt.find("=>") != std::string::npos || stmt.find("->") != std::string::npos ||
                                 stmt.find(';') != std::string::npos;
            if (colon != std::string::npos && reaction_like && is_ident(trim(stmt.substr(0, colon)))) {
                if (cur->has_reaction)
                    throw Error{lineno, "entry '" + cur->id + "' has a second reaction (one per entry)"};
                size_t off = line.find(stmt);
                cur->reaction = parse_reaction(line.substr(0, off + stmt.size()), line.find(':', off), lineno);
                cur->has_reaction = true;
                continue;
            }
            for (const auto& s : split_statements(stmt)) parse_statement(s, lineno, *cur);
        }
        if (raw.empty()) throw Error{std::max(lineno, 1), "no '// @process' entries"};

        std::vector<ProcessEntry> parsed;
        std::set<std::string> ids;
        for (const auto& e : entries_) ids.insert(e.id);
        for (const auto& r : raw) {
            if (!ids.insert(r.id).second) throw Error{r.line, "duplicate process id '" + r.id + "'"};
            parsed.push_back(finish(r, source));
        }
        entries_.insert(entries_.end(), parsed.begin(), parsed.end());
    } catch (const Error& e) {
        return Status::Error(ENS_ERR_PARSE, source + ":" + std::to_string(e.line) + ": " + e.message);
    }
    return Status::Ok();
}

Status ProcessLibrary::load_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return Status::Error(ENS_ERR_IO, "cannot open process library '" + path + "'");
    std::ostringstream ss;
    ss << f.rdbuf();
    if (f.bad()) return Status::Error(ENS_ERR_IO, "error reading process library '" + path + "'");
    return load_text(ss.str(), path);
}

const ProcessEntry* ProcessLibrary::find(const std::string& id) const {
    for (const auto& e : entries_)
        if (e.id == id) return &e;
    return nullptr;
}

size_t ProcessLibrary::count(ProcessKind kind) const {
    return static_cast<size_t>(std::count_if(entries_.begin(), entries_.end(), [&](const ProcessEntry& e) { return e.kind == kind; }));
}

}  // namespace ensgen
