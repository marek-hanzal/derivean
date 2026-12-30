#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <utility>

namespace derivean::engine::surfaceExplorer {

// Vertical proximity threshold [m] within which floating solid sea-ice floes riding dynamic ocean waves require live
// Jolt collision tile refreshes; above this clearance during flight, waves do not rebuild solid terrain.
inline constexpr double seaIceCollisionProximityMeters = 2.5;
// Vertical proximity threshold [m] within which a walking player on or near active liquid surf stays coupled with
// live water elevation updates while flight and dry beaches/cliffs avoid Jolt wave rebuilds.
inline constexpr double liquidSurfCollisionProximityMeters = 3.5;
inline constexpr float minimumActiveWaterMobileDepthMeters = 1.0e-3f;

[[nodiscard]] inline bool hasActiveLocalWaterFlowNearFeet(const LocalSurfaceFlowSnapshot& activeFlow,
                                                          glm::dvec3 direction, double feetElevationMeters,
                                                          double proximityMeters) noexcept {
    if (activeFlow.ambientOnly || !activeFlow.hasActiveMobileFlow || activeFlow.gridSideCells < 2U ||
        !(activeFlow.cellSpacingMeters > 0.0)) {
        return false;
    }
    const std::size_t side = static_cast<std::size_t>(activeFlow.gridSideCells);
    const std::size_t cellCount = side * side;
    if (activeFlow.mobileDepthMeters.size() < cellCount || activeFlow.surfaceElevationMeters.size() < cellCount) {
        return false;
    }
    glm::dvec2 localMeters{0.0, 0.0};
    if (!projectDirectionOntoLocalFlowPatch(activeFlow, direction, localMeters) || !std::isfinite(localMeters.x) ||
        !std::isfinite(localMeters.y)) {
        return false;
    }
    const auto computeCellRange = [&](double localCoordinateMeters) noexcept {
        const double continuous =
            (localCoordinateMeters + activeFlow.halfExtentMeters) / activeFlow.cellSpacingMeters - 0.5;
        const std::size_t lower = static_cast<std::size_t>(std::clamp(continuous, 0.0, static_cast<double>(side - 1U)));
        return std::pair<std::size_t, std::size_t>{lower, std::min(lower + 1U, side - 1U)};
    };
    const auto [minimumColumn, maximumColumn] = computeCellRange(localMeters.x);
    const auto [minimumRow, maximumRow] = computeCellRange(localMeters.y);
    for (std::size_t row = minimumRow; row <= maximumRow; ++row) {
        for (std::size_t column = minimumColumn; column <= maximumColumn; ++column) {
            const std::size_t cellIndex = row * side + column;
            if (activeFlow.mobileDepthMeters[cellIndex] > minimumActiveWaterMobileDepthMeters) {
                const double waterElevationMeters = activeFlow.surfaceElevationMeters[cellIndex];
                if (std::isfinite(waterElevationMeters) &&
                    std::abs(feetElevationMeters - waterElevationMeters) <= proximityMeters) {
                    return true;
                }
            }
        }
    }
    return false;
}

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
    if (relief == nullptr || !std::isfinite(radiusMeters) || !(radiusMeters > 0.0) || !std::isfinite(feetMeters.x) ||
        !std::isfinite(feetMeters.y) || !std::isfinite(feetMeters.z)) {
        return false;
    }

    const glm::dvec3 direction = glm::normalize(
        surfaceDirectionToWorld(explorer, {feetMeters.x / radiusMeters, 1.0, feetMeters.z / radiusMeters}));
    if (!explorer.flying &&
        hasActiveLocalWaterFlowNearFeet(*activeFlow, direction, feetMeters.y, liquidSurfCollisionProximityMeters)) {
        return true;
    }
    if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        return false;
    }
    const auto& planetaryCells = *relief->planetaryCells;
    if (explorer.flying && !planetaryCells.hasAuthoritativeSeaIce) {
        return false;
    }
    if (!explorer.flying && !planetaryCells.hasAuthoritativeSurfaceWater && !planetaryCells.hasAuthoritativeSeaIce) {
        return false;
    }

    std::uint32_t hint = invalidDelaunayTriangleHint;
    double planetarySurfaceElevationMeters = 0.0;
    const SurfaceMaterialSample sample = samplePlanetarySurfaceWithHint(
        planetaryCells, direction, hint, &planetarySurfaceElevationMeters, nullptr, nullptr, true);
    const auto& ocean = sample.oceanSurfaceDecomposition;
    if (!ocean.hasWater) {
        return false;
    }
    if (!explorer.flying &&
        std::abs(feetMeters.y - planetarySurfaceElevationMeters) <= liquidSurfCollisionProximityMeters) {
        return true;
    }
    const bool hasFloatingSeaIceNearby = ocean.seaIceConcentrationFraction > 1.0e-4f ||
                                         ocean.seaIceFreeboardDeltaMeters > 0.0 || ocean.seaIceBlendWeight > 0.0f;
    return hasFloatingSeaIceNearby &&
           std::abs(feetMeters.y - planetarySurfaceElevationMeters) <= seaIceCollisionProximityMeters;
}

// Mixes active !ambientOnly local-flow patchRevision into the collision-bubble overlay revision ONLY when the flow
// affects solid collision at the player's location, leaving SurfaceFrameIdentity::liveOverlayRevision unchanged so
// dirty-rect clipmap updates stay intact.
[[nodiscard]] inline std::uint64_t computeLocalSignedDistanceCollisionOverlayRevision(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::dvec3 feetMeters,
    std::uint64_t baseLiveOverlayRevision) noexcept {
    if (relief == nullptr || !relief->localFlow || !hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) ||
        relief->localFlow->ambientOnly) {
        return baseLiveOverlayRevision;
    }
    const LocalSurfaceFlowSnapshot* activeFlow = relief->localFlow.get();
    if (!doesLocalSurfaceFlowAffectSolidCollision(explorer, relief, activeFlow, radiusMeters, feetMeters)) {
        return baseLiveOverlayRevision;
    }
    const std::uint64_t flowRevision = std::max<std::uint64_t>(activeFlow->patchRevision, 1U);
    return mixSurfaceRevisionHashWord(baseLiveOverlayRevision ^
                                      mixSurfaceRevisionHashWord(flowRevision + baseLiveOverlayRevision));
}

[[nodiscard]] inline std::pair<std::uint64_t, std::uint64_t> computeLocalSignedDistanceCollisionRevisionPair(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::dvec3 feetMeters) noexcept {
    const auto [sourceMatterRevision, baseLiveOverlayRevision] = computeSurfaceCollisionRevisionPair(relief);
    return {sourceMatterRevision, computeLocalSignedDistanceCollisionOverlayRevision(
                                      explorer, relief, radiusMeters, feetMeters, baseLiveOverlayRevision)};
}

} // namespace derivean::engine::surfaceExplorer
