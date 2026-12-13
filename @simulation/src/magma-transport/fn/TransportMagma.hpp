#pragma once

namespace derivean::simulation::planet {

struct MantleFlow;
struct MantleWorkspace;
struct PlanetMaterials;
struct SilicateColumnState;

// Settle after ordinary transport and before the columns are published.
// The caller restores the reserved outlets after the bulk heat exchange.
[[nodiscard]] bool transportMagma(const PlanetMaterials& materials, const SilicateColumnState& columns, double seconds,
                                  MantleWorkspace& workspace, MantleFlow* flow);

} // namespace derivean::simulation::planet
