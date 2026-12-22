#pragma once

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalImpacts {

// Populates regionSetOut with a strict conservative superset of all macro craters and mesoscale craters (across bands
// [0, hoistedEndBandIndex)) that can overlap any point within regionBoundingRadiusMeters of regionCenterUnit.
// Reuses vector capacity inside regionSetOut to avoid per-chunk heap allocations.
void prepareRegionalImpactCraterSet(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
                                    const core::Vector3Double& regionCenterUnit, double regionBoundingRadiusMeters,
                                    std::span<const core::Vector3Double> boundaryDirections,
                                    std::uint32_t centerCellIndex, RegionalImpactCraterSet& regionSetOut,
                                    std::uint32_t endBandIndex = mesoscaleBandCount);

// Evaluates the hoisted RegionalImpactCraterSet at an interior unitDirection with exact mathematical parity to
// evaluateImpactCraterCatalogAtDirection, applying exact per-vertex material-space & 1-ring gating after compact
// world-space rejection and seamlessly evaluating any remaining fine bands per-vertex if needed.
[[nodiscard]] ImpactCraterSample evaluateRegionalImpactCraterSetAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const RegionalImpactCraterSet& regionSet,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr, std::uint32_t endBandIndex = mesoscaleBandCount,
    bool includeGardenedRegolith = true, bool computeTangentSlopes = false, bool elevationOnly = false) noexcept;

} // namespace derivean::simulation::crustalImpacts
