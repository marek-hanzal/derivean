#pragma once

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "surface-relief/fn/EvaluateImpactCraterOpticalOverlay.hpp"
#include "surface-relief/schema/ImpactCraterOpticalState.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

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
    ImpactCraterOpticalState* opticalStateInOut = nullptr) noexcept {
    if (!spatialIndex.hasAnyActiveCraters) {
        return;
    }
    const auto craterSample = simulation::crustalImpacts::evaluateImpactCraterCatalogAtDirection(
        grid, catalog, spatialIndex, direction, nearestCellIndex);
    elevationMetersInOut += craterSample.elevationDeltaMeters;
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
