#pragma once

#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::planet {

struct ThermalBudget;
struct MantleFlow;
struct MantleWorkspace;
struct PlanetMaterials;
struct SilicateColumnState;

// Sample the contact after surface motion. Only the retained part of the
// opening donor can supply it. A failure rejects the private interval.
[[nodiscard]] bool transportMagma(const PlanetMaterials& materials, SilicateColumnState& columns,
                                  time::SimulationClock start, double seconds, MantleWorkspace& workspace,
                                  MantleFlow* flow, ThermalBudget& budget);

} // namespace derivean::simulation::planet
