#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/InternalLocalFlowBilinearStencil.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct LocalWaterFlowSolidStateSignatures {
    std::uint64_t drawdownSignature = 0U;
    std::uint64_t seaIceWaveSignature = 0U;
};

[[nodiscard]] inline bool hasActiveWaterLocalSurfaceFlow(const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    return liveRelief != nullptr && liveRelief->localFlow &&
           surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) &&
           !liveRelief->localFlow->ambientOnly &&
           liveRelief->localFlow->fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water;
}

[[nodiscard]] inline bool isWaterFlowCellDrained(const surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                 bool hasInitialWaterMask, bool hasDepthField,
                                                 std::size_t cellIndex) noexcept {
    if (!hasDepthField) {
        return false;
    }
    const bool wasInitiallyWater = hasInitialWaterMask ? (localFlow.initialWaterMask[cellIndex] != 0U) : true;
    const float mobileDepthMeters = localFlow.mobileDepthMeters[cellIndex];
    const bool isWet =
        std::isfinite(mobileDepthMeters) && mobileDepthMeters > surfaceExplorer::localSurfaceFlowWettingThresholdMeters;
    return wasInitiallyWater && !isWet;
}

// O(1) planetary triangle check determining whether any cell overlapping the local Water flow patch carries
// authoritative sea ice, preventing equatorial/temperate coasts on sea-ice planets from rebuilding bricks at 60 Hz.
[[nodiscard]] inline bool hasLocalWaterFlowSeaIcePotential(
    const surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow) noexcept {
    if (planetary == nullptr || !planetary->hasAuthoritativeSeaIce || !planetary->grid ||
        planetary->hydrosphere.cellSurfaceIceFraction.empty()) {
        return false;
    }
    const double radiusMeters = std::max(localFlow.planetRadiusMeters, 1.0);
    const double halfExtentMeters =
        std::isfinite(localFlow.halfExtentMeters) ? std::max(0.0, localFlow.halfExtentMeters) : 0.0;
    const double angularHalfExtent = halfExtentMeters / radiusMeters;
    const std::array<glm::dvec3, 5U> probeDirections{{
        glm::normalize(localFlow.centerDirectionUnit),
        glm::normalize(localFlow.centerDirectionUnit - localFlow.eastAxisUnit * angularHalfExtent -
                       localFlow.southAxisUnit * angularHalfExtent),
        glm::normalize(localFlow.centerDirectionUnit + localFlow.eastAxisUnit * angularHalfExtent -
                       localFlow.southAxisUnit * angularHalfExtent),
        glm::normalize(localFlow.centerDirectionUnit - localFlow.eastAxisUnit * angularHalfExtent +
                       localFlow.southAxisUnit * angularHalfExtent),
        glm::normalize(localFlow.centerDirectionUnit + localFlow.eastAxisUnit * angularHalfExtent +
                       localFlow.southAxisUnit * angularHalfExtent),
    }};
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    for (const glm::dvec3& direction : probeDirections) {
        const auto located =
            surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(*planetary, direction, triangleHint, false);
        for (const std::uint32_t vertexIndex : located.vertexCellIndices) {
            if (vertexIndex < planetary->hydrosphere.cellSurfaceIceFraction.size() &&
                planetary->hydrosphere.cellSurfaceIceFraction[vertexIndex] > 0.0f) {
                return true;
            }
        }
    }
    return false;
}

// Separates coastal drawdown (initially-water cells drained dry) from polar floating sea-ice wave motion so open-water
// bricks with zero drained cells never thrash at 60 Hz on either temperate or polar coasts.
[[nodiscard]] inline LocalWaterFlowSolidStateSignatures computeLocalWaterFlowSolidStateSignatures(
    const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    LocalWaterFlowSolidStateSignatures signatures{};
    if (!hasActiveWaterLocalSurfaceFlow(liveRelief)) {
        return signatures;
    }
    const auto& localFlow = *liveRelief->localFlow;
    const bool hasSeaIcePotential = hasLocalWaterFlowSeaIcePotential(liveRelief->planetaryCells.get(), localFlow);
    const std::size_t cellCount =
        static_cast<std::size_t>(localFlow.gridSideCells) * static_cast<std::size_t>(localFlow.gridSideCells);
    const bool hasDepthField = localFlow.mobileDepthMeters.size() >= cellCount;
    const bool hasInitialWaterMask = localFlow.initialWaterMask.size() >= cellCount;
    const bool hasElevationField = localFlow.surfaceElevationMeters.size() >= cellCount;

    std::uint64_t drawdownHash = 0x94D049BB133111EBULL;
    surfaceExplorer::detail::mixLocalSurfaceFlowFrameGeometrySignature(drawdownHash, localFlow);
    std::uint64_t seaIceWaveHash = 0xBF58476D1CE4E5B9ULL;
    if (hasSeaIcePotential) {
        surfaceExplorer::detail::mixLocalSurfaceFlowFrameGeometrySignature(seaIceWaveHash, localFlow);
    }

    bool anyDrainedCell = false;
    bool anySeaIceWaterCell = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (isWaterFlowCellDrained(localFlow, hasInitialWaterMask, hasDepthField, cellIndex)) {
            anyDrainedCell = true;
            surfaceExplorer::detail::mixLocalSurfaceFlowSignatureValue(
                drawdownHash, (static_cast<std::uint64_t>(cellIndex) << 1U) | 1U);
        } else if (hasSeaIcePotential) {
            const bool wasInitiallyWater = hasInitialWaterMask ? (localFlow.initialWaterMask[cellIndex] != 0U) : true;
            const float mobileDepthMeters = hasDepthField ? localFlow.mobileDepthMeters[cellIndex] : 0.0f;
            const bool isWet = hasDepthField
                                   ? (std::isfinite(mobileDepthMeters) &&
                                      mobileDepthMeters > surfaceExplorer::localSurfaceFlowWettingThresholdMeters)
                                   : true;
            if (wasInitiallyWater || isWet) {
                anySeaIceWaterCell = true;
                if (hasElevationField && std::isfinite(localFlow.surfaceElevationMeters[cellIndex])) {
                    const auto quantizedElevationMillimeters =
                        static_cast<std::int64_t>(std::llround(localFlow.surfaceElevationMeters[cellIndex] * 1'000.0));
                    surfaceExplorer::detail::mixLocalSurfaceFlowSignatureValue(
                        seaIceWaveHash, static_cast<std::uint64_t>(quantizedElevationMillimeters));
                }
                if (hasDepthField && std::isfinite(mobileDepthMeters)) {
                    const auto quantizedGroundingDepthMillimeters = static_cast<std::int64_t>(
                        std::llround(std::clamp(static_cast<double>(mobileDepthMeters), 0.0, 8.0) * 1'000.0));
                    surfaceExplorer::detail::mixLocalSurfaceFlowSignatureValue(
                        seaIceWaveHash, static_cast<std::uint64_t>(quantizedGroundingDepthMillimeters));
                }
            }
        }
    }

    if (anyDrainedCell) {
        signatures.drawdownSignature = drawdownHash != 0U ? drawdownHash : 1U;
    }
    if (hasSeaIcePotential && anySeaIceWaterCell) {
        signatures.seaIceWaveSignature = seaIceWaveHash != 0U ? seaIceWaveHash : 1U;
    }
    return signatures;
}

// Conservative O(local cells) check determining whether any drained initially-water cell overlaps the padded chart box.
[[nodiscard]] inline bool chartBoundsOverlapDrainedWaterFlowCells(
    const surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const surfaceExplorer::SurfaceExplorer& explorer,
    double radiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) noexcept {
    const std::size_t side = static_cast<std::size_t>(localFlow.gridSideCells);
    const std::size_t cellCount = side * side;
    if (localFlow.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || side < 2U ||
        localFlow.mobileDepthMeters.size() < cellCount) {
        return false;
    }
    const bool hasInitialWaterMask = localFlow.initialWaterMask.size() >= cellCount;
    const surfaceExplorer::detail::LocalFlowChartCellRange cellRange =
        surfaceExplorer::detail::projectChartBoundsOntoLocalFlowCells(localFlow, explorer, radiusMeters,
                                                                      minimumChartMeters, maximumChartMeters, 2);
    if (!cellRange.valid && !cellRange.conservativeFallback) {
        return false;
    }
    const int startRow = cellRange.valid ? cellRange.startRow : 0;
    const int endRow = cellRange.valid ? cellRange.endRow : static_cast<int>(side - 1U);
    const int startColumn = cellRange.valid ? cellRange.startColumn : 0;
    const int endColumn = cellRange.valid ? cellRange.endColumn : static_cast<int>(side - 1U);
    for (int row = startRow; row <= endRow; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
        for (int column = startColumn; column <= endColumn; ++column) {
            if (isWaterFlowCellDrained(localFlow, hasInitialWaterMask, true,
                                       rowOffset + static_cast<std::size_t>(column))) {
                return true;
            }
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
