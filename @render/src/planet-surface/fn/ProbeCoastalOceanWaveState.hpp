#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::render::world {

inline constexpr float minimumActiveOceanWaveHeightMeters = 1.0e-4f;
inline constexpr float minimumActiveOceanWavePeriodSeconds = 0.1f;
inline constexpr double offshoreOceanProbeDepthThresholdMeters = 5.0;
inline constexpr double minimumHorizonOceanProbeDistanceMeters = 4000.0;
inline constexpr double maximumHorizonOceanProbeDistanceMeters = 180000.0;

[[nodiscard]] inline bool hasActiveOceanWaveState(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& decomposition) noexcept {
    return decomposition.hasWater &&
           decomposition.oceanSignificantWaveHeightMeters > minimumActiveOceanWaveHeightMeters &&
           decomposition.oceanPeakWavePeriodSeconds > minimumActiveOceanWavePeriodSeconds;
}

namespace detail {

struct NearestActiveOceanCellCacheKey {
    const void* planetaryPointer = nullptr;
    const void* waveHeightsDataPointer = nullptr;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::size_t cellCount = 0U;
    std::uint32_t observerTriangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    std::int32_t latitudeBucket = 0;
    std::int32_t longitudeBucket = 0;
    std::array<float, 3U> boundaryWaveHeights{};
    [[nodiscard]] bool operator==(const NearestActiveOceanCellCacheKey&) const noexcept = default;
};

struct NearestActiveOceanCellCacheEntry {
    bool populated = false;
    bool foundCell = false;
    std::size_t chosenCellIndex = 0U;
    NearestActiveOceanCellCacheKey key{};
};

[[nodiscard]] inline bool isHydrosphereCellActiveOcean(
    const engine::surfaceExplorer::SurfaceHydrosphereReliefFields& hydrosphere, std::size_t cellIndex) noexcept {
    return hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f &&
           hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex] > minimumActiveOceanWaveHeightMeters &&
           hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex] > minimumActiveOceanWavePeriodSeconds;
}

[[nodiscard]] inline NearestActiveOceanCellCacheKey buildNearestActiveOceanCellCacheKey(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, const glm::dvec3& observerDirectionWorld,
    std::uint32_t observerTriangleHint) noexcept {
    const std::size_t cellCount = planetary.grid->totalCellCount;
    const auto& waveHeights = planetary.hydrosphere.cellOceanSignificantWaveHeightMeters;
    constexpr double radiansToHalfDegreeBuckets = 360.0 / std::numbers::pi;
    return {
        &planetary,
        waveHeights.data(),
        planetary.planetSeed,
        planetary.sourceRunIdentity,
        planetary.sourceMatterRevision,
        cellCount,
        observerTriangleHint,
        static_cast<std::int32_t>(
            std::floor(std::asin(std::clamp(observerDirectionWorld.y, -1.0, 1.0)) * radiansToHalfDegreeBuckets)),
        static_cast<std::int32_t>(
            std::floor(std::atan2(observerDirectionWorld.z, observerDirectionWorld.x) * radiansToHalfDegreeBuckets)),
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

    const auto lookupKey = buildNearestActiveOceanCellCacheKey(planetary, observerDirectionWorld, observerTriangleHint);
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
                offshoreOceanProbeDepthThresholdMeters &&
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

} // namespace detail

[[nodiscard]] inline bool findNearestActivePlanetaryOceanCell(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, const glm::dvec3& observerDirectionWorld,
    std::uint32_t observerTriangleHint, std::uint32_t& triangleHintInOut,
    engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& selectedOceanInOut,
    glm::dvec3& selectedDirectionWorldInOut) noexcept {
    if (!planetary.hasAuthoritativeSurfaceWater || planetary.grid == nullptr) {
        return false;
    }
    const std::size_t cellCount = planetary.grid->totalCellCount;
    const auto& hydrosphere = planetary.hydrosphere;
    if (cellCount == 0U || hydrosphere.cellWaterDepthMeters.size() != cellCount ||
        hydrosphere.cellOceanSignificantWaveHeightMeters.size() != cellCount ||
        hydrosphere.cellOceanPeakWavePeriodSeconds.size() != cellCount) {
        return false;
    }
    const std::size_t chosenCell =
        detail::resolveCachedNearestActiveOceanCellIndex(planetary, observerDirectionWorld, observerTriangleHint);
    if (chosenCell >= cellCount) {
        return false;
    }
    const auto& chosenRaw = planetary.grid->cellDirections[chosenCell];
    const glm::dvec3 chosenDirection =
        glm::normalize(glm::dvec3{chosenRaw.coordinateX, chosenRaw.coordinateY, chosenRaw.coordinateZ});
    const auto candidate = engine::surfaceExplorer::samplePlanetarySurfaceWithHint(
                               planetary, chosenDirection, triangleHintInOut, nullptr, nullptr, nullptr, true)
                               .oceanSurfaceDecomposition;
    if (!hasActiveOceanWaveState(candidate)) {
        return false;
    }
    selectedOceanInOut = candidate;
    selectedDirectionWorldInOut = chosenDirection;
    return true;
}

// Omnidirectionally probes fixed world-aligned 8-compass coastal rings out to the visible horizon (500 m..120 km plus
// altitude-scaled horizon distance) with 100% camera-yaw invariance, falling back to a cached nearest active ocean
// cell so inland frames never scan all Voronoi cells every frame and distant seas never snap on camera rotation.
[[nodiscard]] inline bool probeCoastalOceanWaveDirections(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& observerDirectionWorld, double safeRadiusMeters, std::uint32_t& triangleHintInOut,
    engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& selectedOceanInOut,
    glm::dvec3& selectedDirectionWorldInOut) noexcept {
    using namespace engine::surfaceExplorer;
    if (!planetary.hasAuthoritativeSurfaceWater || planetary.hydrosphere.cellOceanSignificantWaveHeightMeters.empty()) {
        return hasActiveOceanWaveState(selectedOceanInOut);
    }

    const std::uint32_t observerTriangleHint = triangleHintInOut;
    const glm::dvec3 referenceAxis =
        std::abs(observerDirectionWorld.y) < 0.95 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 eastAxis = glm::normalize(glm::cross(referenceAxis, observerDirectionWorld));
    const glm::dvec3 southAxis = glm::normalize(glm::cross(observerDirectionWorld, eastAxis));
    const glm::dvec3 southEastAxis = glm::normalize(eastAxis + southAxis);
    const glm::dvec3 northEastAxis = glm::normalize(eastAxis - southAxis);
    const std::array<glm::dvec3, 8U> probeTangents{eastAxis,      -eastAxis,      southAxis,     -southAxis,
                                                   southEastAxis, -southEastAxis, northEastAxis, -northEastAxis};

    const double eyeAltitude = glm::length(view.eyeMeters + glm::dvec3{0.0, safeRadiusMeters, 0.0}) - safeRadiusMeters;
    const double effectiveAltitude = std::max({explorer.altitudeMeters, eyeAltitude, 10.0});
    const double horizonProbeMeters =
        std::clamp(0.75 * std::sqrt(2.0 * safeRadiusMeters * effectiveAltitude), minimumHorizonOceanProbeDistanceMeters,
                   maximumHorizonOceanProbeDistanceMeters);
    std::array<double, 6U> probeDistancesMeters{500.0, 4000.0, 16000.0, 48000.0, 120000.0, horizonProbeMeters};
    std::sort(probeDistancesMeters.begin(), probeDistancesMeters.end());

    bool foundActive = hasActiveOceanWaveState(selectedOceanInOut);
    for (const double probeDistanceMeters : probeDistancesMeters) {
        const double angularOffset = probeDistanceMeters / safeRadiusMeters;
        const double cosineOffset = std::cos(angularOffset);
        const double sineOffset = std::sin(angularOffset);
        bool foundOffshoreInRing = false;
        for (const glm::dvec3& tangentWorld : probeTangents) {
            const glm::dvec3 probeDirection =
                glm::normalize(observerDirectionWorld * cosineOffset + tangentWorld * sineOffset);
            const auto candidate = samplePlanetarySurfaceWithHint(planetary, probeDirection, triangleHintInOut, nullptr,
                                                                  nullptr, nullptr, true)
                                       .oceanSurfaceDecomposition;
            if (!hasActiveOceanWaveState(candidate)) {
                continue;
            }
            const bool candidateOffshore =
                candidate.effectiveWaterDepthMeters >= offshoreOceanProbeDepthThresholdMeters;
            const bool currentOffshore =
                foundActive && selectedOceanInOut.effectiveWaterDepthMeters >= offshoreOceanProbeDepthThresholdMeters;
            if (!foundActive || (candidateOffshore && !currentOffshore) ||
                (candidateOffshore == currentOffshore &&
                 candidate.oceanSignificantWaveHeightMeters > selectedOceanInOut.oceanSignificantWaveHeightMeters)) {
                selectedOceanInOut = candidate;
                selectedDirectionWorldInOut = probeDirection;
                foundActive = true;
            }
            foundOffshoreInRing = foundOffshoreInRing || candidateOffshore;
        }
        if (foundOffshoreInRing) {
            break;
        }
    }
    if (!foundActive) {
        foundActive =
            findNearestActivePlanetaryOceanCell(planetary, observerDirectionWorld, observerTriangleHint,
                                                triangleHintInOut, selectedOceanInOut, selectedDirectionWorldInOut);
    }
    return foundActive;
}

} // namespace derivean::render::world
