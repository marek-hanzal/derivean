#pragma once

#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeDetailBudget.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes {

// Layer 3 (Local Feature): evaluates VolumeChannel (3D SDF + data-driven material optics) and FluidChannel (per-column
// molten silicate or liquid water + sea ice, zero global ocean) plus orthogonal live surficial modifiers (deposited
// material, rainfall wetness, 3D snow/ice mantle cap). queryPositionMeters is planet-centered Cartesian coordinates
// [m].
[[nodiscard]] LocalFeatureArchetypeResult evaluateLocalFeatureArchetype(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, const ArchetypeDetailBudget& detailBudget = {},
    const ArchetypeDebugSettings& debugSettings = {}) noexcept;

} // namespace derivean::engine::terrainArchetypes
