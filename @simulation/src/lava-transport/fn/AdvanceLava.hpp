#pragma once

#include <span>

namespace derivean::world {
struct Terrain;
}

namespace derivean::simulation::planet {
struct FaultState;
struct MagmaPath;
struct MantleFlow;
struct MantleWorkspace;
struct PlanetMaterials;
struct SilicateColumnState;
struct ThermalBudget;

[[nodiscard]] bool returnLostSupport(const FaultState& faults, MantleWorkspace& workspace);

[[nodiscard]] bool advanceLava(const PlanetMaterials& materials, SilicateColumnState& columns, ThermalBudget& budget,
                               const world::Terrain& terrain, std::span<const MagmaPath> paths,
                               MantleWorkspace& workspace, MantleFlow* flow);

} // namespace derivean::simulation::planet
