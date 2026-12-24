#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Vertical proximity threshold [m] within which floating solid sea-ice floes riding dynamic ocean waves require live
// Jolt collision tile refreshes; above this clearance or over ice-free liquid water, waves do not rebuild solid
// terrain.
inline constexpr double seaIceCollisionProximityMeters = 2.5;

[[nodiscard]] inline bool doesLocalSurfaceFlowAffectSolidCollision(const SurfaceExplorer& explorer,
                                                                   const SurfaceRelief* relief,
                                                                   const LocalSurfaceFlowSnapshot* activeFlow,
                                                                   double radiusMeters,
                                                                   glm::dvec3 feetMeters) noexcept {
    if (activeFlow == nullptr) {
        return false;
    }
    if (activeFlow->fluidKind != SurfaceFlowFluidKind::Water) {
        return true;
    }
    if (relief == nullptr || !relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells) ||
        !relief->planetaryCells->hasAuthoritativeSeaIce) {
        return false;
    }
    if (!std::isfinite(radiusMeters) || !(radiusMeters > 0.0) || !std::isfinite(feetMeters.x) ||
        !std::isfinite(feetMeters.y) || !std::isfinite(feetMeters.z)) {
        return false;
    }

    const glm::dvec3 direction = glm::normalize(
        surfaceDirectionToWorld(explorer, {feetMeters.x / radiusMeters, 1.0, feetMeters.z / radiusMeters}));
    std::uint32_t hint = invalidDelaunayTriangleHint;
    double planetarySurfaceElevationMeters = 0.0;
    const SurfaceMaterialSample sample = samplePlanetarySurfaceWithHint(
        *relief->planetaryCells, direction, hint, &planetarySurfaceElevationMeters, nullptr, nullptr, true);
    const auto& ocean = sample.oceanSurfaceDecomposition;
    const bool hasFloatingSeaIceNearby =
        ocean.hasWater && (ocean.seaIceConcentrationFraction > 1.0e-4f || ocean.seaIceFreeboardDeltaMeters > 0.0 ||
                           ocean.seaIceBlendWeight > 0.0f);
    return hasFloatingSeaIceNearby &&
           std::abs(feetMeters.y - planetarySurfaceElevationMeters) <= seaIceCollisionProximityMeters;
}

} // namespace derivean::engine::surfaceExplorer
