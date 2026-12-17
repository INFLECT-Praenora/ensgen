// Model export to Antimony (spec section 12) and the reader that loads an export back (seed models).
#pragma once

#include "config.hpp"  // Status
#include "model.hpp"

#include <string>

namespace ensgen {

// Header fields of an export; empty fields are left out.
struct ExportInfo {
    std::string library_hash;
    std::string seed, slot, attempt, data_version, fitness;
    // The first data time, where fitness starts simulating; the export reproduces EnsGen's trajectory when simulated
    // from this time (Antimony has no start time). Members carry the data's first values as initial values.
    std::string start_time;
};

// A complete Antimony model that loads in Tellurium and reproduces EnsGen's trajectory. Rate laws are written in
// amount per time: the reaction's concentration rate times its compartment volume, with the volume factor written
// out when the volume isn't 1 or the reaction crosses compartments. Multipliers are written inline. `// @...`
// comments carry the structure (origin, provenance, multipliers, bounds, species kind) so the export can be read
// back with import_antimony. The model must have been rebuilt.
std::string export_antimony(const Model& m, const ExportInfo& info = {});

// Reads text written by export_antimony into a model (rebuilt, ready to simulate). All or nothing; errors are
// ENS_ERR_PARSE with "source:line: message".
Status import_antimony(const std::string& text, const std::string& source, Model& out);

}  // namespace ensgen
