#pragma once

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/PrepareRegionalImpactCraterSet.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-relief/fn/EvaluateImpactCraterOpticalOverlay.hpp"
#include "surface-relief/schema/ImpactCraterOpticalState.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Single authoritative deep-time impact crater relief and ejecta-albedo overlay shared across
// EvaluatePlanetaryCascadePoint, UnifiedAuthoritativeElevationSampler, and sampleAuthoritativeSurfaceDatum
// so orbital, 3D surface, collision, POI, and MCP elevation readings agree with zero drift.
inline void applyAuthoritativeImpactCraterOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const simulation::crustalImpacts::ImpactCraterCatalog& catalog,
    const simulation::crustalImpacts::ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& direction,
    std::uint32_t nearestCellIndex, double& elevationMetersInOut, glm::vec3* matteAlbedoRgbInOut = nullptr,
    ImpactCraterOpticalState* opticalStateInOut = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept {
    if (!spatialIndex.hasAnyActiveCraters) {
        return;
    }
    const bool elevationOnly = (matteAlbedoRgbInOut == nullptr);
    const auto craterSample =
        (regionalImpactCraters != nullptr && regionalImpactCraters->valid)
            ? simulation::crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                  grid, catalog, spatialIndex, *regionalImpactCraters, direction, nearestCellIndex, preLocatedVertices,
                  preLocatedWeights, simulation::crustalImpacts::mesoscaleBandCount, true, false, elevationOnly)
            : simulation::crustalImpacts::evaluateImpactCraterCatalogAtDirection(grid, catalog, spatialIndex, direction,
                                                                                 nearestCellIndex, false, elevationOnly,
                                                                                 preLocatedVertices, preLocatedWeights);
    elevationMetersInOut += craterSample.elevationDeltaMeters;
    if (elevationOnly) {
        return;
    }
    const bool hasOpticalContribution =
        craterSample.exposedOpticalExcavationDepthMeters > 0.0 || craterSample.wallTalusFraction > 0.0 ||
        craterSample.ejectaThicknessMeters > 0.0 || craterSample.ejectaRayIntensity > 0.0 ||
        craterSample.brecciaDamageBoost > 0.0 || craterSample.boulderCoverage > 0.0 ||
        craterSample.regolithRoughnessVariation != 0.0;
    if (matteAlbedoRgbInOut != nullptr && hasOpticalContribution) {
        if (opticalStateInOut != nullptr) {
            accumulateImpactCraterOpticalChannels(
                *opticalStateInOut, *matteAlbedoRgbInOut, craterSample.exposedOpticalExcavationDepthMeters,
                craterSample.wallTalusFraction, craterSample.ejectaThicknessMeters, craterSample.ejectaRayIntensity,
                craterSample.brecciaDamageBoost, craterSample.boulderCoverage, craterSample.regolithRoughnessVariation);
            applyImpactCraterOpticalState(*opticalStateInOut, *matteAlbedoRgbInOut);
        } else {
            applyImpactCraterOpticalOverlay(
                craterSample.exposedOpticalExcavationDepthMeters, craterSample.wallTalusFraction,
                craterSample.ejectaThicknessMeters, craterSample.ejectaRayIntensity, craterSample.brecciaDamageBoost,
                craterSample.boulderCoverage, craterSample.regolithRoughnessVariation, *matteAlbedoRgbInOut);
        }
    }
}

} // namespace derivean::engine::surfaceExplorer
