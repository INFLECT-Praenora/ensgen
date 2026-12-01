// Process library (spec section 5): the building blocks mutation draws from, read from files written in a
// restricted subset of Antimony. EnsGen has no built-in entries (PI decision, 2026-11-23): every process,
// curated or template, comes from a loaded file, normally the curated.ant that plbuild writes.
#pragma once

#include "config.hpp"  // Status
#include "expr.hpp"
#include "model.hpp"   // MultiplierType

#include <string>
#include <vector>

namespace ensgen {

enum class ProcessKind { Curated, Anonymous, Modifier };
const char* process_kind_name(ProcessKind k);

struct SlotStoich {
    int slot = 0;  // index into ProcessEntry::species
    double coeff = 1;
};

// A species of a process. In a curated entry it is a real species placed in a compartment; in an anonymous
// or modifier entry it is a placeholder (role) bound to a species when the process is inserted.
struct ProcessSpecies {
    std::string name;
    std::string compartment;  // curated only
    std::string identity;     // curated only, optional: identity annotation URI
};

struct ProcessParam {
    std::string name;
    double value = 0;
    double lower = 0, upper = 0;
    bool value_given = false;  // false: anonymous entry without a value; starts log-uniform within bounds
};

struct ProcessEntry {
    std::string id;
    ProcessKind kind = ProcessKind::Curated;
    std::string source;  // provenance, e.g. BIOMD0000000427:R5 (curated)
    std::string file;    // where the entry was read, for messages
    int line = 0;        // line of its `// @process` header
    bool reversible = false;  // written with `->`

    // Species slots of `rate`, in this order: consumed, then produced, then influencing (in the rate law
    // only), each in order of first appearance.
    std::vector<ProcessSpecies> species;
    std::vector<SlotStoich> consumed;
    std::vector<SlotStoich> produced;
    std::vector<int> influencing;
    Expression rate;
    std::vector<ProcessParam> params;  // same order as rate.param_names()

    // Modifier entries only: the multiplier type, from the form of the expression (see library.cpp).
    MultiplierType multiplier = MultiplierType::Linear;
};

class ProcessLibrary {
public:
    // Parses `text` and adds its entries. All or nothing: on any error nothing is added. `source` names the
    // file in messages (`<string>` for text passed directly). Errors: ENS_ERR_PARSE with "source:line: ...".
    Status load_text(const std::string& text, const std::string& source);
    Status load_file(const std::string& path);  // ENS_ERR_IO if the file can't be read

    const std::vector<ProcessEntry>& entries() const { return entries_; }
    const ProcessEntry* find(const std::string& id) const;
    size_t count(ProcessKind kind) const;

private:
    std::vector<ProcessEntry> entries_;
};

}  // namespace ensgen
