#include "config.hpp"

#include "ensgen.h"

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>

namespace ensgen {

const char* type_name(KeyType t) {
    switch (t) {
        case KeyType::Int: return "int";
        case KeyType::Double: return "double";
        case KeyType::Bool: return "bool";
        case KeyType::String: return "string";
        case KeyType::IntList: return "int list";
    }
    return "?";
}

namespace {

KeyDef make(const char* name, KeyType type, Value def) {
    KeyDef k;
    k.name = name;
    k.type = type;
    k.default_value = std::move(def);
    return k;
}

KeyDef I(const char* name, int64_t def, std::optional<double> min = std::nullopt,
         std::optional<double> max = std::nullopt) {
    KeyDef k = make(name, KeyType::Int, def);
    k.min = min;
    k.max = max;
    return k;
}

KeyDef D(const char* name, double def, std::optional<double> min = std::nullopt, bool min_open = false,
         std::optional<double> max = std::nullopt) {
    KeyDef k = make(name, KeyType::Double, def);
    k.min = min;
    k.min_open = min_open;
    k.max = max;
    return k;
}

KeyDef B(const char* name, bool def) { return make(name, KeyType::Bool, def); }

KeyDef S(const char* name, const char* def, std::vector<std::string> choices = {}) {
    KeyDef k = make(name, KeyType::String, std::string(def));
    k.choices = std::move(choices);
    return k;
}

KeyDef Prob(const char* name, double def) { return D(name, def, 0.0, false, 1.0); }

std::vector<KeyDef> make_table() {
    std::vector<KeyDef> t = {
        I("ensemble.size", 20, 1),
        I("ensemble.max_failed_runs", 100, 0),
        I("run.max_generations", 10000, 1),
        I("run.resume_max_generations", 10000, 1),
        I("run.max_rhs_evals", 0, 0),
        B("run.reduce", false),
        I("run.extra_generations", 0, 0),
        I("population.size", 50, 2),
        S("init.mode", "random", {"random", "seed"}),
        I("init.reactions", 6, 1),
        B("init.observed_from_data", true),
        D("fitness.threshold", 1.0, 0.0, true),
        D("fitness.kill_threshold", 5.0, 0.0, true),
        D("fitness.rel_sigma", 0.1, 0.0, true),
        D("fitness.complexity_weight", 0.01, 0.0),
        B("fitness.early_stop", false),
        D("fitness.horizon", 0.0, 0.0),
        D("selection.survival_fraction", 0.3, 0.0, true, 1.0),
        I("selection.elites_per_niche", 1, 0),
        // Spec default 0.3, raised in M6: the distance runs from 0 to 2, and at 0.3 small models split into
        // near-singleton niches (R1 from random init converged 13/20 at 0.3, 19/20 at 0.7).
        D("speciation.distance_threshold", 1.0, 0.0, false, 2.0),
        I("speciation.stagnation_generations", 50, 1),
        // Adaptive distance threshold (not in the spec), on since 2026-12-12: a fixed threshold suits R2 (1.0)
        // and small curated libraries (R4, 0.3) differently; steering toward 10 niches serves both.
        I("speciation.target_niches", 10, 0),
        D("speciation.threshold_step", 0.05, 0.0, true, 2.0),
        Prob("mutate.structural.prob", 0.3),
        Prob("mutate.param.per_param_prob", 0.1),
        D("mutate.param.scale", 0.1, 0.0, true),
        Prob("mutate.curated_fraction", 0.5),
        Prob("mutate.new_hidden_species.prob", 0.2),
        B("mutate.require_connected", true),
        D("mutate.add_reaction.weight", 1.0, 0.0),
        D("mutate.remove_reaction.weight", 2.0, 0.0),
        D("mutate.change_ratelaw.weight", 1.0, 0.0),
        D("mutate.add_regulator.weight", 1.0, 0.0),
        D("mutate.remove_regulator.weight", 1.0, 0.0),
        D("mutate.add_transport.weight", 0.5, 0.0),
        D("mutate.rebind.weight", 1.0, 0.0),
        D("mutate.new_param.span", 1.0, 0.0),
        I("network.max_reactions", 30, 1),
        I("network.max_hidden_species", 5, 0),
        D("data.t_start", 0.0),
        D("data.t_end", 0.0, 0.0),
        I("data.n_points", 0, 0),
        D("integrator.rtol", 1e-4, 0.0, true),
        D("integrator.atol", 1e-7, 0.0, true),
        I("integrator.max_steps", 5000, 1),
        I("integrator.max_rhs_evals", 50000, 0),
        I("rng.seed", 1),
        I("threads", 0, 0),
        S("log.level", "warn", {"error", "warn", "info", "debug"}),
        S("log.file", ""),
    };
    // Test-only (spec section 11): queued pushes take effect at these generation counts.
    KeyDef push = make("debug.push_at_generation", KeyType::IntList, std::vector<int64_t>{});
    push.min = 0;
    t.push_back(push);
    for (auto& k : t)
        if (std::string(k.name) == "run.resume_max_generations") k.default_from = "run.max_generations";
    return t;
}

std::string trim(const std::string& s) {
    const char* ws = " \t\r\n";
    auto b = s.find_first_not_of(ws);
    if (b == std::string::npos) return "";
    auto e = s.find_last_not_of(ws);
    return s.substr(b, e - b + 1);
}

std::string fmt_double(double v) {
    std::ostringstream os;
    os.precision(17);
    os << v;
    return os.str();
}

bool parse_int(const std::string& s, int64_t& out) {
    if (s.empty()) return false;
    size_t i = (s[0] == '-' || s[0] == '+') ? 1 : 0;
    if (i == s.size()) return false;
    for (size_t j = i; j < s.size(); ++j)
        if (s[j] < '0' || s[j] > '9') return false;
    errno = 0;
    char* end = nullptr;
    long long v = std::strtoll(s.c_str(), &end, 10);
    if (errno == ERANGE || *end != '\0') return false;
    out = static_cast<int64_t>(v);
    return true;
}

bool parse_double(const std::string& s, double& out) {
    if (s.empty()) return false;
    // strtod accepts "inf", "nan" and hex floats; allow only plain decimal numbers.
    for (char c : s)
        if (!((c >= '0' && c <= '9') || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E')) return false;
    errno = 0;
    char* end = nullptr;
    double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || errno == ERANGE || !std::isfinite(v)) return false;
    out = v;
    return true;
}

bool parse_bool(const std::string& s, bool& out) {
    if (s == "true" || s == "1") { out = true; return true; }
    if (s == "false" || s == "0") { out = false; return true; }
    return false;
}

bool parse_int_list(const std::string& s, std::vector<int64_t>& out) {
    out.clear();
    std::string t = trim(s);
    if (t.empty()) return true;
    std::stringstream ss(t);
    std::string item;
    while (std::getline(ss, item, ',')) {
        int64_t v;
        if (!parse_int(trim(item), v)) return false;
        out.push_back(v);
    }
    return !t.empty() && t.back() != ',';
}

// A string value in a config file: either bare text (up to an unquoted '#'), or "double quoted" with
// \" and \\ escapes, so a value can contain '#'. A comment may follow the closing quote.
bool parse_string_value(const std::string& raw, std::string& out, std::string& err) {
    std::string s = trim(raw);
    if (s.empty() || s[0] != '"') {
        out = s;
        return true;
    }
    out.clear();
    size_t i = 1;
    for (; i < s.size(); ++i) {
        char c = s[i];
        if (c == '\\') {
            if (i + 1 >= s.size() || (s[i + 1] != '"' && s[i + 1] != '\\')) {
                err = "only \\\" and \\\\ escapes are allowed in a quoted string";
                return false;
            }
            out += s[++i];
        } else if (c == '"') {
            break;
        } else {
            out += c;
        }
    }
    if (i >= s.size()) {
        err = "missing closing quote";
        return false;
    }
    std::string after = trim(s.substr(i + 1));
    if (!after.empty() && after[0] != '#') {
        err = "text after closing quote";
        return false;
    }
    return true;
}

KeyType type_of(const Value& v) {
    switch (v.index()) {
        case 0: return KeyType::Int;
        case 1: return KeyType::Double;
        case 2: return KeyType::Bool;
        case 3: return KeyType::String;
        default: return KeyType::IntList;
    }
}

std::string range_text(const KeyDef& d) {
    std::string lo = d.min ? (d.min_open ? "> " : ">= ") + fmt_double(*d.min) : "";
    std::string hi = d.max ? "<= " + fmt_double(*d.max) : "";
    if (!lo.empty() && !hi.empty()) return lo + " and " + hi;
    return lo + hi;
}

}  // namespace

const std::vector<KeyDef>& key_table() {
    static const std::vector<KeyDef> table = make_table();
    return table;
}

const KeyDef* find_key(const std::string& name) {
    for (const auto& k : key_table())
        if (name == k.name) return &k;
    return nullptr;
}

Config::Config() = default;

Value Config::effective(const KeyDef& def) const {
    auto it = values_.find(def.name);
    if (it != values_.end()) return it->second;
    if (def.default_from) return effective(*find_key(def.default_from));
    return def.default_value;
}

Status Config::check_range(const KeyDef& d, const Value& v) const {
    auto bad = [&](const std::string& shown) {
        return Status::Error(ENS_ERR_ARG, "key '" + std::string(d.name) + "': value " + shown +
                                              " is out of range (must be " + range_text(d) + ")");
    };
    auto in_range = [&](double x) {
        if (d.min && (d.min_open ? x <= *d.min : x < *d.min)) return false;
        if (d.max && x > *d.max) return false;
        return true;
    };
    switch (d.type) {
        case KeyType::Int: {
            int64_t x = std::get<int64_t>(v);
            if (!in_range(static_cast<double>(x))) return bad(std::to_string(x));
            break;
        }
        case KeyType::Double: {
            double x = std::get<double>(v);
            if (!std::isfinite(x))
                return Status::Error(ENS_ERR_ARG, "key '" + std::string(d.name) + "': value must be finite");
            if (!in_range(x)) return bad(fmt_double(x));
            break;
        }
        case KeyType::String: {
            const auto& s = std::get<std::string>(v);
            if (!d.choices.empty()) {
                bool found = false;
                std::string list;
                for (const auto& c : d.choices) {
                    found = found || c == s;
                    list += (list.empty() ? "" : ", ") + c;
                }
                if (!found)
                    return Status::Error(ENS_ERR_ARG, "key '" + std::string(d.name) + "': value '" + s +
                                                          "' is not one of: " + list);
            }
            break;
        }
        case KeyType::IntList:
            for (int64_t x : std::get<std::vector<int64_t>>(v))
                if (!in_range(static_cast<double>(x)))
                    return Status::Error(ENS_ERR_ARG, "key '" + std::string(d.name) + "': element " +
                                                          std::to_string(x) + " is out of range (must be " +
                                                          range_text(d) + ")");
            break;
        case KeyType::Bool: break;
    }
    return Status::Ok();
}

Status Config::set(const std::string& key, const Value& v) {
    const KeyDef* d = find_key(key);
    if (!d) return Status::Error(ENS_ERR_ARG, "unknown configuration key '" + key + "'");
    if (type_of(v) != d->type)
        return Status::Error(ENS_ERR_ARG, "key '" + key + "' has type " + type_name(d->type) + ", not " +
                                              type_name(type_of(v)));
    Status s = check_range(*d, v);
    if (!s.ok()) return s;
    values_[d->name] = v;
    return Status::Ok();
}

Status Config::set_from_text(const std::string& key, const std::string& text) {
    const KeyDef* d = find_key(key);
    if (!d) return Status::Error(ENS_ERR_ARG, "unknown configuration key '" + key + "'");
    auto bad = [&](const std::string& extra = "") {
        return Status::Error(ENS_ERR_ARG, "key '" + key + "' has type " + type_name(d->type) + "; '" + text +
                                              "' is not a valid " + type_name(d->type) + extra);
    };
    switch (d->type) {
        case KeyType::Int: {
            int64_t v;
            if (!parse_int(text, v)) return bad();
            return set(key, v);
        }
        case KeyType::Double: {
            double v;
            if (!parse_double(text, v)) return bad();
            return set(key, v);
        }
        case KeyType::Bool: {
            bool v;
            if (!parse_bool(text, v)) return bad(" (use true or false)");
            return set(key, v);
        }
        case KeyType::String: return set(key, text);
        case KeyType::IntList: {
            std::vector<int64_t> v;
            if (!parse_int_list(text, v)) return bad(" (use comma-separated integers)");
            return set(key, v);
        }
    }
    return Status::Error(ENS_ERR_INTERNAL, "unhandled key type");
}

Status Config::get(const std::string& key, KeyType wanted, Value& out) const {
    const KeyDef* d = find_key(key);
    if (!d) return Status::Error(ENS_ERR_ARG, "unknown configuration key '" + key + "'");
    // ens_get_string also reads int-list keys, as their text form.
    bool text_of_list = wanted == KeyType::String && d->type == KeyType::IntList;
    if (d->type != wanted && !text_of_list)
        return Status::Error(ENS_ERR_ARG, "key '" + key + "' has type " + type_name(d->type) + ", not " +
                                              type_name(wanted));
    out = effective(*d);
    if (text_of_list) out = to_text(out);
    return Status::Ok();
}

std::string Config::to_text(const Value& v) {
    switch (v.index()) {
        case 0: return std::to_string(std::get<int64_t>(v));
        case 1: return fmt_double(std::get<double>(v));
        case 2: return std::get<bool>(v) ? "true" : "false";
        case 3: return std::get<std::string>(v);
        default: {
            std::string s;
            for (int64_t x : std::get<std::vector<int64_t>>(v)) s += (s.empty() ? "" : ",") + std::to_string(x);
            return s;
        }
    }
}

Status Config::load_text(const std::string& text, const std::string& source) {
    Config staged = *this;
    std::istringstream in(text);
    std::string line;
    int lineno = 0;
    auto at = [&](int code, const std::string& msg) {
        return Status::Error(code, source + ":" + std::to_string(lineno) + ": " + msg);
    };
    while (std::getline(in, line)) {
        ++lineno;
        if (lineno == 1 && line.size() >= 3 && line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
        std::string t = trim(line);
        if (t.empty() || t[0] == '#') continue;
        auto eq = t.find('=');
        if (eq == std::string::npos) return at(ENS_ERR_PARSE, "expected 'key = value'");
        std::string key = trim(t.substr(0, eq));
        std::string rest = t.substr(eq + 1);
        if (key.empty()) return at(ENS_ERR_PARSE, "missing key before '='");
        for (char c : key)
            if (c == ' ' || c == '\t') return at(ENS_ERR_PARSE, "key '" + key + "' contains a space");
        const KeyDef* d = find_key(key);
        if (!d) return at(ENS_ERR_ARG, "unknown configuration key '" + key + "'");
        std::string value;
        if (d->type == KeyType::String) {
            std::string err;
            std::string r = trim(rest);
            if (r.empty() || r[0] != '"') {
                auto hash = r.find('#');
                if (hash != std::string::npos) r = trim(r.substr(0, hash));
            }
            if (!parse_string_value(r, value, err)) return at(ENS_ERR_PARSE, "key '" + key + "': " + err);
        } else {
            auto hash = rest.find('#');
            value = trim(hash == std::string::npos ? rest : rest.substr(0, hash));
            if (value.empty()) return at(ENS_ERR_PARSE, "missing value for key '" + key + "'");
        }
        Status s = staged.set_from_text(key, value);
        if (!s.ok()) return at(s.code, s.message);
    }
    Status s = staged.check_consistency();
    if (!s.ok()) return Status::Error(s.code, source + ": " + s.message);
    *this = std::move(staged);
    return Status::Ok();
}

Status Config::load_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return Status::Error(ENS_ERR_IO, "cannot open config file '" + path + "'");
    std::ostringstream ss;
    ss << f.rdbuf();
    if (f.bad()) return Status::Error(ENS_ERR_IO, "error reading config file '" + path + "'");
    return load_text(ss.str(), path);
}

Status Config::check_consistency() const {
    double thr = std::get<double>(effective(*find_key("fitness.threshold")));
    double kill = std::get<double>(effective(*find_key("fitness.kill_threshold")));
    if (kill < thr)
        return Status::Error(ENS_ERR_ARG, "fitness.kill_threshold (" + fmt_double(kill) +
                                              ") must be >= fitness.threshold (" + fmt_double(thr) + ")");
    double t0 = std::get<double>(effective(*find_key("data.t_start")));
    double t1 = std::get<double>(effective(*find_key("data.t_end")));
    if (t1 != 0.0 && t1 <= t0)
        return Status::Error(ENS_ERR_ARG, "data.t_end (" + fmt_double(t1) + ") must be > data.t_start (" +
                                              fmt_double(t0) + "), or 0 for not set");
    return Status::Ok();
}

}  // namespace ensgen
