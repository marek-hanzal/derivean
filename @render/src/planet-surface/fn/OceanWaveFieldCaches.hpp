#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::render::world::detail {

inline constexpr float cacheMinimumActiveWaveHeightMeters = 1.0e-4f;
inline constexpr float cacheMinimumActiveWavePeriodSeconds = 0.1f;
inline constexpr double cacheOffshoreProbeDepthThresholdMeters = 5.0;

struct PlanetaryWaveFieldIdentityKey {
    const void* planetaryPointer = nullptr;
    const void* waveHeightsDataPointer = nullptr;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::size_t cellCount = 0U;
    std::array<float, 3U> boundaryWaveHeights{};
    [[nodiscard]] bool operator==(const PlanetaryWaveFieldIdentityKey&) const noexcept = default;
};

struct NearestActiveOceanCellCacheKey {
    PlanetaryWaveFieldIdentityKey identity{};
    std::uint32_t observerTriangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    std::int32_t latitudeBucket = 0;
    std::int32_t longitudeBucket = 0;
    [[nodiscard]] bool operator==(const NearestActiveOceanCellCacheKey&) const noexcept = default;
};

struct NearestActiveOceanCellCacheEntry {
    bool populated = false;
    bool foundCell = false;
    std::size_t chosenCellIndex = 0U;
    NearestActiveOceanCellCacheKey key{};
};

struct CoastalOceanProbeCacheKey {
    PlanetaryWaveFieldIdentityKey identity{};
    std::uint64_t radiusBits = 0U;
    std::int64_t observerBucketX = 0;
    std::int64_t observerBucketY = 0;
    std::int64_t observerBucketZ = 0;
    std::int32_t horizonProbeBucket = 0;
    bool initialOceanActive = false;
    bool initialOceanOffshore = false;
    std::uint32_t initialSignificantWaveHeightBits = 0U;
    [[nodiscard]] bool operator==(const CoastalOceanProbeCacheKey&) const noexcept = default;
};

struct CoastalOceanProbeCacheEntry {
    bool populated = false;
    bool foundOceanWaves = false;
    CoastalOceanProbeCacheKey key{};
    engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition selectedOcean{};
    glm::dvec3 selectedDirectionWorld{0.0, 1.0, 0.0};
};

[[nodiscard]] inline bool isHydrosphereCellActiveOcean(
    const engine::surfaceExplorer::SurfaceHydrosphereReliefFields& hydrosphere, std::size_t cellIndex) noexcept {
    return hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f &&
           hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex] > cacheMinimumActiveWaveHeightMeters &&
           hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex] > cacheMinimumActiveWavePeriodSeconds;
}

[[nodiscard]] inline PlanetaryWaveFieldIdentityKey buildPlanetaryWaveFieldIdentityKey(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary) noexcept {
    const std::size_t cellCount = planetary.grid->totalCellCount;
    const auto& waveHeights = planetary.hydrosphere.cellOceanSignificantWaveHeightMeters;
    return {
        &planetary,
        waveHeights.data(),
        planetary.planetSeed,
        planetary.sourceRunIdentity,
        planetary.sourceMatterRevision,
        planetary.sourceCrustalSurfaceRevision,
        cellCount,
        {waveHeights[0U], waveHeights[cellCount / 2U], waveHeights[cellCount - 1U]},
    };
}

[[nodiscard]] inline std::size_t resolveCachedNearestActiveOceanCellIndex(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, const glm::dvec3& observerDirectionWorld,
    std::uint32_t observerTriangleHint) noexcept {
    const std::size_t cellCount = planetary.grid->totalCellCount;
    const auto& hydrosphere = planetary.hydrosphere;
    constexpr std::size_t cacheSlotCount = 8U;
    thread_local std::array<NearestActiveOceanCellCacheEntry, cacheSlotCount> nearestOceanCache{};
    thread_local std::size_t nextCacheEvictionSlot = 0U;

    constexpr double radiansToHalfDegreeBuckets = 360.0 / std::numbers::pi;
    const NearestActiveOceanCellCacheKey lookupKey{
        buildPlanetaryWaveFieldIdentityKey(planetary),
        observerTriangleHint,
        static_cast<std::int32_t>(
            std::floor(std::asin(std::clamp(observerDirectionWorld.y, -1.0, 1.0)) * radiansToHalfDegreeBuckets)),
        static_cast<std::int32_t>(
            std::floor(std::atan2(observerDirectionWorld.z, observerDirectionWorld.x) * radiansToHalfDegreeBuckets)),
    };
    for (const auto& entry : nearestOceanCache) {
        if (!entry.populated || !(entry.key == lookupKey)) {
            continue;
        }
        if (!entry.foundCell) {
            return cellCount;
        }
        if (entry.chosenCellIndex < cellCount && isHydrosphereCellActiveOcean(hydrosphere, entry.chosenCellIndex)) {
            return entry.chosenCellIndex;
        }
        break;
    }

    std::size_t nearestOffshoreCell = cellCount;
    std::size_t nearestAnyActiveCell = cellCount;
    double bestOffshoreAlignment = -2.0;
    double bestAnyAlignment = -2.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!isHydrosphereCellActiveOcean(hydrosphere, cellIndex)) {
            continue;
        }
        const auto& cellDirection = planetary.grid->cellDirections[cellIndex];
        const double alignment = cellDirection.coordinateX * observerDirectionWorld.x +
                                 cellDirection.coordinateY * observerDirectionWorld.y +
                                 cellDirection.coordinateZ * observerDirectionWorld.z;
        if (static_cast<double>(hydrosphere.cellWaterDepthMeters[cellIndex]) >=
                cacheOffshoreProbeDepthThresholdMeters &&
            alignment > bestOffshoreAlignment) {
            bestOffshoreAlignment = alignment;
            nearestOffshoreCell = cellIndex;
        }
        if (alignment > bestAnyAlignment) {
            bestAnyAlignment = alignment;
            nearestAnyActiveCell = cellIndex;
        }
    }
    const std::size_t chosenCell = nearestOffshoreCell < cellCount ? nearestOffshoreCell : nearestAnyActiveCell;
    nearestOceanCache[nextCacheEvictionSlot] = {true, chosenCell < cellCount, chosenCell, lookupKey};
    nextCacheEvictionSlot = (nextCacheEvictionSlot + 1U) % cacheSlotCount;
    return chosenCell;
}

[[nodiscard]] inline CoastalOceanProbeCacheKey buildCoastalOceanProbeCacheKey(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, const glm::dvec3& observerDirectionWorld,
    double safeRadiusMeters, double horizonProbeMeters, bool initialOceanActive, bool initialOceanOffshore,
    float initialSignificantWaveHeightMeters) noexcept {
    constexpr double observerBucketSizeMeters = 64.0;
    const double bucketScale = safeRadiusMeters / observerBucketSizeMeters;
    return {
        buildPlanetaryWaveFieldIdentityKey(planetary),
        std::bit_cast<std::uint64_t>(safeRadiusMeters),
        static_cast<std::int64_t>(std::llround(observerDirectionWorld.x * bucketScale)),
        static_cast<std::int64_t>(std::llround(observerDirectionWorld.y * bucketScale)),
        static_cast<std::int64_t>(std::llround(observerDirectionWorld.z * bucketScale)),
        static_cast<std::int32_t>(std::llround(horizonProbeMeters / 500.0)),
        initialOceanActive,
        initialOceanActive && initialOceanOffshore,
        initialOceanActive ? std::bit_cast<std::uint32_t>(initialSignificantWaveHeightMeters) : 0U,
    };
}

[[nodiscard]] inline bool lookupOrStoreCoastalOceanProbeCache(
    const CoastalOceanProbeCacheKey& cacheKey, bool storeNewResult, bool foundOceanWavesIn,
    engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& selectedOceanInOut,
    glm::dvec3& selectedDirectionWorldInOut, bool& foundOceanWavesOut) noexcept {
    constexpr std::size_t probeCacheSlotCount = 8U;
    thread_local std::array<CoastalOceanProbeCacheEntry, probeCacheSlotCount> coastalProbeCache{};
    thread_local std::size_t nextProbeEvictionSlot = 0U;
    if (!storeNewResult) {
        for (const auto& entry : coastalProbeCache) {
            if (entry.populated && entry.key == cacheKey) {
                foundOceanWavesOut = entry.foundOceanWaves;
                if (entry.foundOceanWaves) {
                    selectedOceanInOut = entry.selectedOcean;
                    selectedDirectionWorldInOut = entry.selectedDirectionWorld;
                }
                return true;
            }
        }
        return false;
    }
    coastalProbeCache[nextProbeEvictionSlot] = {true, foundOceanWavesIn, cacheKey, selectedOceanInOut,
                                                selectedDirectionWorldInOut};
    nextProbeEvictionSlot = (nextProbeEvictionSlot + 1U) % probeCacheSlotCount;
    return true;
}

} // namespace derivean::render::world::detail
