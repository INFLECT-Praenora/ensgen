// Model representation (spec section 4): a plain, copyable value that the ODE function reads directly.
// Mutation edits this structure and calls rebuild(); nothing is reloaded or recompiled from text.
#pragma once

#include "expr.hpp"

#include <memory>
#include <string>
#include <vector>

namespace ensgen {

struct Compartment {
    std::string name;
    double volume = 1;
};

enum class SpeciesKind { Observed, Hidden };

struct Species {
    std::string id;      // entity name + compartment, e.g. IL6_blood
    std::string entity;  // e.g. IL6
    int compartment = 0;
    SpeciesKind kind = SpeciesKind::Hidden;
    double initial = 0;
    double init_lower = 0, init_upper = 0;  // bounds of an evolvable initial value (log scale)
    std::string identity;  // identity annotation URI carried over from a curated process (optional)
};

struct Parameter {
    std::string name;  // owned by one reaction: <reaction id>_<name>, e.g. J7_k
    double lower = 0, upper = 0;  // bounds, used on a log scale
};

struct Stoich {
    int species = 0;
    double coeff = 1;
};

enum class MultiplierType { Linear, Activation, Inhibition };
const char* multiplier_name(MultiplierType t);

// A regulation multiplier: full rate = base rate x each multiplier. Its expression has one species slot
// (the influencing species) and its own parameters.
struct Multiplier {
    MultiplierType type = MultiplierType::Linear;
    std::string origin;  // template id, e.g. M_ACT
    int species = 0;
    std::vector<int> params;  // local parameter i of `expr` -> model parameter index
    Expression expr;
};

struct Reaction {
    std::string id;
    std::string origin;  // curated process id or anonymous template id
    std::string source;  // provenance of a curated process, e.g. BIOMD0000000427:R5 (optional)
    std::vector<Stoich> consumed;
    std::vector<Stoich> produced;
    std::vector<int> influencing;  // species in the rate law that are neither consumed nor produced
    Expression rate;               // base rate; species slots map through `slots`
    std::vector<int> slots;        // local species slot i of `rate` -> model species index
    std::vector<int> params;       // local parameter i of `rate` -> model parameter index
    std::vector<Multiplier> multipliers;
};

// Initial value, lower and upper bound of a parameter given with a reaction or multiplier.
struct ParamValue {
    double value = 0;
    double lower = 0, upper = 0;
};

class Model {
public:
    Model() : compartments_(std::make_shared<const std::vector<Compartment>>()) {}
    explicit Model(std::shared_ptr<const std::vector<Compartment>> compartments)
        : compartments_(std::move(compartments)) {}

    // The compartment set is fixed per handle and shared by all models (spec section 4).
    const std::vector<Compartment>& compartments() const { return *compartments_; }
    const std::shared_ptr<const std::vector<Compartment>>& compartments_ptr() const { return compartments_; }
    // Switches to another compartment set with the same names and volumes in the same order (a seed model read
    // from text joins the handle's set). Throws std::invalid_argument if they differ.
    void set_compartments(std::shared_ptr<const std::vector<Compartment>> c);

    std::vector<Species> species;
    std::vector<Parameter> params;
    std::vector<double> param_values;  // same order as params; contiguous for the evaluator
    std::vector<Reaction> reactions;

    int find_species(const std::string& id) const;
    int find_param(const std::string& name) const;
    int find_reaction(const std::string& id) const;

    int add_species(const Species& s);  // throws std::invalid_argument on a duplicate id or bad compartment

    // Adds a reaction. `slots` binds the rate expression's species names (in order) to model species;
    // consumed and produced refer to model species. Slot species that are neither consumed nor produced
    // become influencing species. `values` gives each of the expression's parameters, in order; they are
    // copied into the model as <id>_<name>. Returns the reaction index. Call rebuild() before evaluating.
    int add_reaction(const std::string& id, const std::string& origin, const Expression& rate,
                     const std::vector<int>& slots, const std::vector<Stoich>& consumed,
                     const std::vector<Stoich>& produced, const std::vector<ParamValue>& values);

    // Attaches a multiplier to a reaction. The expression has one species slot (bound to `species`); its
    // parameters are copied as <reaction id>_m<k>_<name>, k counting the reaction's multipliers from 1.
    void add_multiplier(int reaction, MultiplierType type, const std::string& origin, const Expression& expr,
                        int species, const std::vector<ParamValue>& values);

    // Replaces a reaction's rate law and origin, keeping its id, bindings and multipliers (change-rate-law
    // mutation). `slots` binds the new expression's species; consumed/produced may change stoichiometry only
    // through the caller. The old parameters are removed and the new ones copied as <id>_<name>.
    void replace_rate(int reaction, const std::string& origin, const Expression& rate, const std::vector<int>& slots,
                      const std::vector<Stoich>& consumed, const std::vector<Stoich>& produced,
                      const std::vector<ParamValue>& values);

    // Removes multiplier k of a reaction; the remaining multipliers' parameters are renamed so they stay
    // numbered m1, m2, ... in order. Then removes unused parameters and hidden species.
    void remove_multiplier(int reaction, int k);

    // Removes a reaction, then every parameter no reaction uses and every hidden species no reaction uses.
    void remove_reaction(int reaction);
    void remove_unused();

    // Recomputes the caches below from the structure. Must be called after any structural change.
    void rebuild();

    // Evaluation (spec section 6, step 1): full rate of every reaction, concentration per time in the
    // reaction's compartment. `stack` needs stack_size() doubles. Allocates nothing.
    void eval_rates(const double* conc, double* rates, double* stack) const;
    size_t stack_size() const { return stack_size_; }

    // Cached by rebuild(): per-reaction programs with model indices, sparse net stoichiometry by
    // reaction (entries stoich[stoich_start[j] .. stoich_start[j+1])), volumes.
    std::vector<Program> rate_programs;
    std::vector<Program> multiplier_programs;
    std::vector<int> multiplier_start;  // per reaction, into multiplier_programs; size reactions+1
    std::vector<Stoich> stoich;
    std::vector<int> stoich_start;
    std::vector<double> species_volume;
    std::vector<double> reaction_volume;

private:
    std::shared_ptr<const std::vector<Compartment>> compartments_;
    size_t stack_size_ = 0;
};

// Structural signature (spec section 4). A reaction's signature is its origin, its bound species (consumed,
// produced and influencing, by species id) and its set of (multiplier type, influencing species) pairs.
// A model's signature is the sorted set of its reaction signatures: independent of reaction order and of
// parameter and reaction naming.
std::string reaction_signature(const Model& m, const Reaction& r);
std::vector<std::string> signature(const Model& m);

// Speciation distance (spec section 7): |Sa symmetric-difference Sb| / max(|Sa|, |Sb|); 0 for two empty models.
double signature_distance(const std::vector<std::string>& a, const std::vector<std::string>& b);

}  // namespace ensgen
