// Mutation events and model initialization (spec section 7).
#pragma once

#include "config.hpp"
#include "library.hpp"
#include "model.hpp"
#include "rng.hpp"

#include <memory>
#include <string>
#include <vector>

namespace ensgen {

struct MutationSettings {
    double structural_prob = 0.3;     // mutate.structural.prob
    double per_param_prob = 0.1;      // mutate.param.per_param_prob
    double param_scale = 0.1;         // mutate.param.scale (spec 0.2; 0.1 since 2026-12-17, README)
    double curated_fraction = 0.5;    // mutate.curated_fraction
    double new_hidden_prob = 0.2;     // mutate.new_hidden_species.prob
    // Operator weights, in the order of enum Operator (structural operators only).
    double weights[7] = {1, 2, 1, 1, 1, 0.5, 1};  // ..., mutate.add_transport.weight, mutate.rebind.weight
    int max_reactions = 30;           // network.max_reactions
    int max_hidden = 5;               // network.max_hidden_species
    int init_reactions = 6;           // init.reactions
    double new_param_span = 1;        // mutate.new_param.span: a new anonymous parameter starts log-uniform within
                                      // its library value x 10^(+-span) (0: within its bounds, as in the spec)
    bool observed_from_data = true;   // init.observed_from_data: observed initial values are not evolved
    bool require_connected = true;    // mutate.require_connected: a structural change may not leave species in a
                                      // subnetwork with no observed species (or add to one)
};
MutationSettings mutation_settings(const Config& c);

enum class Operator { AddReaction, RemoveReaction, ChangeRateLaw, AddRegulator, RemoveRegulator, AddTransport, Rebind, Parameters };
const char* operator_name(Operator op);

// Everything mutation needs that doesn't change during a run: the process library sorted by use, the
// compartments, the observed species, and the range for evolvable initial values.
class MutationContext {
public:
    // Throws std::invalid_argument if an observed species can't be placed in a compartment: its id must be
    // <entity>_<compartment> for one of the compartments (or any name when there is only one compartment).
    MutationContext(const ProcessLibrary& lib, std::shared_ptr<const std::vector<Compartment>> compartments,
                    std::vector<std::string> observed, double init_lower, double init_upper, MutationSettings settings);

    const MutationSettings& settings() const { return settings_; }
    const std::shared_ptr<const std::vector<Compartment>>& compartments() const { return compartments_; }
    const std::vector<std::string>& observed() const { return observed_; }
    double init_lower() const { return init_lower_; }
    double init_upper() const { return init_upper_; }

    // A model with the compartments and the observed species only.
    Model empty_model() const;

    // Library entries by use. Curated entries whose compartments don't all exist are left out.
    std::vector<const ProcessEntry*> curated, anonymous, transport, modifiers;
    // Entry of a reaction's origin, or nullptr.
    const ProcessEntry* entry(const std::string& id) const;

    // Splits a species id into entity and compartment; false if no compartment fits.
    bool place(const std::string& id, std::string& entity, int& compartment) const;

private:
    const ProcessLibrary* lib_;
    std::shared_ptr<const std::vector<Compartment>> compartments_;
    std::vector<std::string> observed_;
    double init_lower_, init_upper_;
    MutationSettings settings_;
};

// One mutation event: structural with probability structural_prob (operator drawn by weight and redrawn when
// it has nothing to act on or would exceed a size limit), otherwise a parameter mutation. The model is rebuilt.
Operator mutate(Model& m, const MutationContext& ctx, Rng& rng);

// Parameter mutation: each parameter and each evolvable initial value, with probability per_param_prob,
// p <- p exp(s N(0,1)), clamped to its bounds.
void mutate_parameters(Model& m, const MutationContext& ctx, Rng& rng);

// Applies one structural operator. Returns false, leaving the model unchanged, when the operator has nothing to
// act on or the result would exceed a size limit. `must` (AddReaction only): a species the new reaction must
// involve, or -1.
bool apply_operator(Model& m, Operator op, const MutationContext& ctx, Rng& rng, int must = -1);

// Random initialization (init.mode = random): every observed species in at least one reaction first (this may take
// more than init_reactions reactions), then random processes from the library up to init_reactions in all. Throws
// std::invalid_argument naming the species if an observed species can't be put in a reaction (more than
// network.max_reactions needed, or no library process fits it).
Model random_model(const MutationContext& ctx, Rng& rng);

// Makes a seed model (read from an export) fit this context: joins its compartment set, marks the observed
// species observed and the rest hidden, adds observed species it lacks, removes subnetworks without an observed
// species (prune_unanchored, with mutate.require_connected), and checks limits. Throws
// std::invalid_argument with the reason if it can't.
Model prepare_seed(const Model& seed, const MutationContext& ctx);

// Checks every structural invariant; returns "" if the model is valid, else what is wrong.
std::string validate_model(const Model& m, const MutationContext& ctx);

// Species in connected subnetworks that contain no observed species. A reaction links all the species it involves:
// consumed, produced, rate-law-only species (catalysts, modifiers) and its regulators' species. Such species can't
// affect any prediction.
int unanchored_species(const Model& m);

// Removes the reactions of every subnetwork without an observed species, then the hidden species and parameters
// left unused (Model::remove_unused), so afterwards unanchored_species(m) is 0. Returns the number of reactions
// removed.
int prune_unanchored(Model& m);

int hidden_count(const Model& m);

}  // namespace ensgen
