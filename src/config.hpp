// Configuration store: every key of spec section 9, with its type, default and allowed range.
#pragma once

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace ensgen {

enum class KeyType { Int, Double, Bool, String, IntList };

const char* type_name(KeyType t);

using Value = std::variant<int64_t, double, bool, std::string, std::vector<int64_t>>;

// Result of a configuration operation: a status code from ensgen.h and, on failure, a message.
struct Status {
    int code = 0;  // ENS_OK
    std::string message;
    bool ok() const { return code == 0; }
    static Status Ok() { return {}; }
    static Status Error(int code, std::string message) { return {code, std::move(message)}; }
};

struct KeyDef {
    const char* name = nullptr;
    KeyType type = KeyType::Int;
    Value default_value{};
    // Range checks. For Int and Double: min/max (inclusive unless *_open). For String: allowed values
    // (empty = any). For IntList: min applies to every element.
    std::optional<double> min{};
    bool min_open = false;
    std::optional<double> max{};
    std::vector<std::string> choices{};
    // Key whose current value is the default until this key is set (run.resume_max_generations).
    const char* default_from = nullptr;
};

// All keys in the order of spec section 9.
const std::vector<KeyDef>& key_table();
const KeyDef* find_key(const std::string& name);

class Config {
public:
    Config();

    Status set(const std::string& key, const Value& v);
    // Sets a key from its text form, as written in a config file. The text is parsed by the key's type.
    Status set_from_text(const std::string& key, const std::string& text);
    Status get(const std::string& key, KeyType wanted, Value& out) const;
    // Text form of a value: used by ens_get_string for every key type that has one (string, int list).
    static std::string to_text(const Value& v);

    // Loads `key = value` lines. All or nothing: on any error the store is unchanged.
    // `source` names the file in messages.
    Status load_text(const std::string& text, const std::string& source);
    Status load_file(const std::string& path);

    // Checks between keys (fitness.kill_threshold >= fitness.threshold, data.t_end > data.t_start).
    // Done after a config file loads and again when a run starts, not on each set, so keys can be set
    // in any order.
    Status check_consistency() const;

private:
    Status check_range(const KeyDef& def, const Value& v) const;
    Value effective(const KeyDef& def) const;

    std::map<std::string, Value> values_;  // keys that were set explicitly
};

}  // namespace ensgen
