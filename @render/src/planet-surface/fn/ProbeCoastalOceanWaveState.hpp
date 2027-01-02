#pragma once

#include "planet-surface/fn/OceanWaveFieldCaches.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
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

namespace derivean::render::world {

inline constexpr float minimumActiveOceanWaveHeightMeters = detail::cacheMinimumActiveWaveHeightMeters;
inline constexpr float minimumActiveOceanWavePeriodSeconds = detail::cacheMinimumActiveWavePeriodSeconds;
inline constexpr double offshoreOceanProbeDepthThresholdMeters = detail::cacheOffshoreProbeDepthThresholdMeters;
inline constexpr double minimumHorizonOceanProbeDistanceMeters = 4000.0;
inline constexpr double maximumHorizonOceanProbeDistanceMeters = 180000.0;

[[nodiscard]] inline bool hasActiveOceanWaveState(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& decomposition) noexcept {
    return decomposition.hasWater &&
           decomposition.oceanSignificantWaveHeightMeters > minimumActiveOceanWaveHeightMeters &&
           decomposition.oceanPeakWavePeriodSeconds > minimumActiveOceanWavePeriodSeconds;
}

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
                               planetary, chosenDirection, triangleHintInOut, nullptr, nullptr, nullptr, true, nullptr,
                               engine::regionalLandscape::mesoscaleFilterWidthEndMeters)
                               .oceanSurfaceDecomposition;
    if (!hasActiveOceanWaveState(candidate)) {
        return false;
    }
    selectedOceanInOut = candidate;
    selectedDirectionWorldInOut = chosenDirection;
    return true;
}

// Omnidirectionally probes fixed world-aligned 8-compass coastal rings out to the visible horizon (500 m..120 km plus
// altitude-scaled horizon distance) with 100% camera-yaw invariance and quantized observer/revision caching.
[[nodiscard]] inline bool probeCoastalOceanWaveDirections(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& observerDirectionWorld, double safeRadiusMeters, std::uint32_t& triangleHintInOut,
    engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& selectedOceanInOut,
    glm::dvec3& selectedDirectionWorldInOut) noexcept {
    using namespace engine::surfaceExplorer;
    if (!planetary.hasAuthoritativeSurfaceWater || planetary.grid == nullptr || planetary.grid->totalCellCount == 0U ||
        planetary.hydrosphere.cellOceanSignificantWaveHeightMeters.size() != planetary.grid->totalCellCount) {
        return hasActiveOceanWaveState(selectedOceanInOut);
    }

    const double eyeAltitude = glm::length(view.eyeMeters + glm::dvec3{0.0, safeRadiusMeters, 0.0}) - safeRadiusMeters;
    const double effectiveAltitude = std::max({explorer.altitudeMeters, eyeAltitude, 10.0});
    const double horizonProbeMeters =
        std::clamp(0.75 * std::sqrt(2.0 * safeRadiusMeters * effectiveAltitude), minimumHorizonOceanProbeDistanceMeters,
                   maximumHorizonOceanProbeDistanceMeters);
    const bool initialOceanActive = hasActiveOceanWaveState(selectedOceanInOut);
    const detail::CoastalOceanProbeCacheKey cacheKey = detail::buildCoastalOceanProbeCacheKey(
        planetary, observerDirectionWorld, safeRadiusMeters, horizonProbeMeters, initialOceanActive,
        initialOceanActive && selectedOceanInOut.effectiveWaterDepthMeters >= offshoreOceanProbeDepthThresholdMeters,
        initialOceanActive ? selectedOceanInOut.oceanSignificantWaveHeightMeters : 0.0f);
    bool cachedFound = false;
    if (detail::lookupOrStoreCoastalOceanProbeCache(cacheKey, false, false, selectedOceanInOut,
                                                    selectedDirectionWorldInOut, cachedFound)) {
        return cachedFound;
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
            const auto candidate =
                samplePlanetarySurfaceWithHint(planetary, probeDirection, triangleHintInOut, nullptr, nullptr, nullptr,
                                               true, nullptr, engine::regionalLandscape::mesoscaleFilterWidthEndMeters)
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
    static_cast<void>(detail::lookupOrStoreCoastalOceanProbeCache(cacheKey, true, foundActive, selectedOceanInOut,
                                                                  selectedDirectionWorldInOut, cachedFound));
    return foundActive;
}

} // namespace derivean::render::world
