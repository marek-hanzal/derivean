#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Single authoritative deep-time impact crater relief and ejecta-albedo overlay shared across
// EvaluatePlanetaryCascadePoint, UnifiedAuthoritativeElevationSampler, and sampleAuthoritativeSurfaceDatum
// so orbital, 3D surface, collision, POI, and MCP elevation readings agree with zero drift.
inline void applyAuthoritativeImpactCraterOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const simulation::crustalImpacts::ImpactCraterCatalog& catalog,
    const simulation::crustalImpacts::ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& direction,
    std::uint32_t nearestCellIndex, double& elevationMetersInOut, glm::vec3* matteAlbedoRgbInOut = nullptr) noexcept {
    if (!spatialIndex.hasAnyActiveCraters) {
        return;
    }
    const auto craterSample = simulation::crustalImpacts::evaluateImpactCraterCatalogAtDirection(
        grid, catalog, spatialIndex, direction, nearestCellIndex);
    elevationMetersInOut += craterSample.elevationDeltaMeters;
    if (matteAlbedoRgbInOut != nullptr &&
        (craterSample.ejectaThicknessMeters > 0.0 || craterSample.brecciaDamageBoost > 0.0)) {
        const double opticalBlanket = 1.0 - std::exp(-craterSample.ejectaThicknessMeters /
                                                     simulation::crustalImpacts::ejectaOpticalBlanketingScaleMeters);
        const float ejectaTint =
            static_cast<float>(std::clamp(0.22 * opticalBlanket + 0.10 * craterSample.brecciaDamageBoost, 0.0, 0.30));
        const glm::vec3 freshBrecciaAlbedo{0.24f, 0.22f, 0.195f};
        *matteAlbedoRgbInOut = (1.0f - ejectaTint) * (*matteAlbedoRgbInOut) + ejectaTint * freshBrecciaAlbedo;
    }
}

} // namespace derivean::engine::surfaceExplorer
