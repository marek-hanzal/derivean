#pragma once

#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes {

// Evaluates Band A true 3D Dual Contouring signed-distance perturbation [m] (negative expands solid outward into
// overhangs/ledges/pillars; positive carves inward into crevasses/undercuts).
[[nodiscard]] double evaluateArchetypeThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double horizontalFilterWidthMeters) noexcept;

// Evaluates Band A true 3D outward-normal-gated surface matter attribution for an extracted vertex.
[[nodiscard]] ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters) noexcept;

} // namespace derivean::engine::terrainArchetypes
