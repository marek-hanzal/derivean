#pragma once

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline void mixVolumetricWaterSignatureValue(std::uint64_t& signatureInOut, std::uint64_t value) noexcept {
    signatureInOut ^= value + 0x9E3779B97F4A7C15ULL + (signatureInOut << 6U) + (signatureInOut >> 2U);
}

inline void mixVolumetricWaterSignatureDouble(std::uint64_t& signatureInOut, double value) noexcept {
    mixVolumetricWaterSignatureValue(signatureInOut, std::bit_cast<std::uint64_t>(value == 0.0 ? 0.0 : value));
}

[[nodiscard]] inline bool hasActiveWaterLocalSurfaceFlow(const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    return liveRelief != nullptr && liveRelief->localFlow &&
           surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) &&
           !liveRelief->localFlow->ambientOnly &&
           liveRelief->localFlow->fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water;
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

// Computes a deterministic signature of Water SWE state that can alter 3D volumetric solid bricks (polar sea-ice
// elevation/grounding/drawdown or coastal seabed drawdown). Returns 0 for oscillating open-water waves with no local
// sea ice and no drained cells so temperate coastal bricks never thrash at 60 Hz.
[[nodiscard]] inline std::uint64_t computeLocalWaterFlowSolidStateSignature(
    const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    if (!hasActiveWaterLocalSurfaceFlow(liveRelief)) {
        return 0U;
    }
    const auto& localFlow = *liveRelief->localFlow;
    const bool hasSeaIcePotential = hasLocalWaterFlowSeaIcePotential(liveRelief->planetaryCells.get(), localFlow);
    const std::size_t cellCount =
        static_cast<std::size_t>(localFlow.gridSideCells) * static_cast<std::size_t>(localFlow.gridSideCells);
    const bool hasDepthField = localFlow.mobileDepthMeters.size() >= cellCount;
    const bool hasInitialWaterMask = localFlow.initialWaterMask.size() >= cellCount;
    const bool hasElevationField = localFlow.surfaceElevationMeters.size() >= cellCount;

    std::uint64_t signature = 0x94D049BB133111EBULL;
    mixVolumetricWaterSignatureDouble(signature, localFlow.centerDirectionUnit.x);
    mixVolumetricWaterSignatureDouble(signature, localFlow.centerDirectionUnit.y);
    mixVolumetricWaterSignatureDouble(signature, localFlow.centerDirectionUnit.z);
    mixVolumetricWaterSignatureDouble(signature, localFlow.eastAxisUnit.x);
    mixVolumetricWaterSignatureDouble(signature, localFlow.eastAxisUnit.y);
    mixVolumetricWaterSignatureDouble(signature, localFlow.eastAxisUnit.z);
    mixVolumetricWaterSignatureDouble(signature, localFlow.southAxisUnit.x);
    mixVolumetricWaterSignatureDouble(signature, localFlow.southAxisUnit.y);
    mixVolumetricWaterSignatureDouble(signature, localFlow.southAxisUnit.z);
    mixVolumetricWaterSignatureDouble(signature, localFlow.halfExtentMeters);
    mixVolumetricWaterSignatureDouble(signature, localFlow.cellSpacingMeters);
    mixVolumetricWaterSignatureValue(signature, localFlow.gridSideCells);
    mixVolumetricWaterSignatureValue(signature, hasSeaIcePotential ? 1U : 0U);

    bool anyDrainedCell = false;
    bool anySeaIceWaterCell = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool wasInitiallyWater = hasInitialWaterMask ? (localFlow.initialWaterMask[cellIndex] != 0U) : true;
        const float mobileDepthMeters = hasDepthField ? localFlow.mobileDepthMeters[cellIndex] : 0.0f;
        const bool isWet = hasDepthField ? (mobileDepthMeters > 1.0e-4f) : true;
        if (wasInitiallyWater && !isWet) {
            anyDrainedCell = true;
            mixVolumetricWaterSignatureValue(signature, (static_cast<std::uint64_t>(cellIndex) << 1U) | 1U);
        } else if (hasSeaIcePotential && (wasInitiallyWater || isWet)) {
            anySeaIceWaterCell = true;
            if (hasElevationField && std::isfinite(localFlow.surfaceElevationMeters[cellIndex])) {
                const auto quantizedElevationMillimeters =
                    static_cast<std::int64_t>(std::llround(localFlow.surfaceElevationMeters[cellIndex] * 1'000.0));
                mixVolumetricWaterSignatureValue(signature, static_cast<std::uint64_t>(quantizedElevationMillimeters));
            }
            if (hasDepthField && std::isfinite(mobileDepthMeters)) {
                const auto quantizedGroundingDepthMillimeters = static_cast<std::int64_t>(
                    std::llround(std::clamp(static_cast<double>(mobileDepthMeters), 0.0, 8.0) * 1'000.0));
                mixVolumetricWaterSignatureValue(signature,
                                                 static_cast<std::uint64_t>(quantizedGroundingDepthMillimeters));
            }
        }
    }

    if (!anyDrainedCell && !(hasSeaIcePotential && anySeaIceWaterCell)) {
        return 0U;
    }
    return signature != 0U ? signature : 1U;
}

[[nodiscard]] inline bool localWaterFlowAffectsVolumetricSolidBricks(
    const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    if (!hasActiveWaterLocalSurfaceFlow(liveRelief)) {
        return false;
    }
    const auto& localFlow = *liveRelief->localFlow;
    const bool hasSeaIcePotential = hasLocalWaterFlowSeaIcePotential(liveRelief->planetaryCells.get(), localFlow);
    const std::size_t cellCount =
        static_cast<std::size_t>(localFlow.gridSideCells) * static_cast<std::size_t>(localFlow.gridSideCells);
    const bool hasDepthField = localFlow.mobileDepthMeters.size() >= cellCount;
    const bool hasInitialWaterMask = localFlow.initialWaterMask.size() >= cellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool wasInitiallyWater = hasInitialWaterMask ? (localFlow.initialWaterMask[cellIndex] != 0U) : true;
        const bool isWet = hasDepthField ? (localFlow.mobileDepthMeters[cellIndex] > 1.0e-4f) : true;
        if (wasInitiallyWater && !isWet) {
            return true;
        }
        if (hasSeaIcePotential && (wasInitiallyWater || isWet)) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
