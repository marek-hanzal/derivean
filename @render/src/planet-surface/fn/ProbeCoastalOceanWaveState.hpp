#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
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

[[nodiscard]] inline glm::dvec3 projectSurfaceTangentUnitOrFallback(const glm::dvec3& vector,
                                                                    const glm::dvec3& normalUnit,
                                                                    const glm::dvec3& fallbackUnit) noexcept {
    const glm::dvec3 tangent = vector - glm::dot(vector, normalUnit) * normalUnit;
    const double tangentLength = glm::length(tangent);
    return tangentLength > 1.0e-6 ? (tangent / tangentLength) : glm::normalize(fallbackUnit);
}

[[nodiscard]] inline bool findNearestActivePlanetaryOceanCell(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, const glm::dvec3& observerDirectionWorld,
    std::uint32_t& triangleHintInOut, engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& selectedOceanInOut,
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

    std::size_t nearestOffshoreCell = cellCount;
    double bestOffshoreAlignment = -2.0;
    std::size_t nearestAnyActiveCell = cellCount;
    double bestAnyAlignment = -2.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float waterDepthMeters = hydrosphere.cellWaterDepthMeters[cellIndex];
        const float significantWaveHeightMeters = hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex];
        const float peakWavePeriodSeconds = hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex];
        if (!(waterDepthMeters > 0.0f) || !(significantWaveHeightMeters > minimumActiveOceanWaveHeightMeters) ||
            !(peakWavePeriodSeconds > minimumActiveOceanWavePeriodSeconds)) {
            continue;
        }
        const auto& cellDirection = planetary.grid->cellDirections[cellIndex];
        const double alignment = cellDirection.coordinateX * observerDirectionWorld.x +
                                 cellDirection.coordinateY * observerDirectionWorld.y +
                                 cellDirection.coordinateZ * observerDirectionWorld.z;
        if (static_cast<double>(waterDepthMeters) >= offshoreOceanProbeDepthThresholdMeters &&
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

// Probes forward and lateral coastal ocean rings out to the visible horizon (500 m..120 km plus altitude-scaled
// horizon distance) when the observer stands on dry land or shallow surf, falling back to the nearest active ocean
// cell on water worlds so distant coastal seas never snap between flat mirror and active waves.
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

    const glm::dvec3 forwardChart =
        projectSurfaceTangentUnitOrFallback(view.look, view.radialUp, glm::cross(view.radialUp, view.right));
    const glm::dvec3 rightChart =
        projectSurfaceTangentUnitOrFallback(view.right, view.radialUp, glm::cross(forwardChart, view.radialUp));
    const glm::dvec3 forwardWorld = glm::normalize(surfaceDirectionToWorld(explorer, forwardChart));
    const glm::dvec3 rightWorld = glm::normalize(surfaceDirectionToWorld(explorer, rightChart));
    const std::array<glm::dvec3, 5U> probeTangentsWorld{{
        forwardWorld,
        glm::normalize(forwardWorld + rightWorld),
        glm::normalize(forwardWorld - rightWorld),
        rightWorld,
        -rightWorld,
    }};

    const double eyeAltitudeAboveSphereMeters =
        glm::length(view.eyeMeters + glm::dvec3{0.0, safeRadiusMeters, 0.0}) - safeRadiusMeters;
    const double effectiveAltitudeMeters = std::max({explorer.altitudeMeters, eyeAltitudeAboveSphereMeters, 10.0});
    const double dynamicHorizonProbeMeters =
        std::clamp(0.75 * std::sqrt(2.0 * safeRadiusMeters * effectiveAltitudeMeters),
                   minimumHorizonOceanProbeDistanceMeters, maximumHorizonOceanProbeDistanceMeters);
    std::array<double, 6U> probeDistancesMeters{{
        500.0,
        4000.0,
        16000.0,
        48000.0,
        120000.0,
        dynamicHorizonProbeMeters,
    }};
    std::sort(probeDistancesMeters.begin(), probeDistancesMeters.end());

    bool foundActive = hasActiveOceanWaveState(selectedOceanInOut);
    for (const double probeDistanceMeters : probeDistancesMeters) {
        const double angularOffset = probeDistanceMeters / safeRadiusMeters;
        const double cosineOffset = std::cos(angularOffset);
        const double sineOffset = std::sin(angularOffset);
        bool foundOffshoreInRing = false;
        for (const glm::dvec3& tangentWorld : probeTangentsWorld) {
            const glm::dvec3 probeDirection =
                glm::normalize(observerDirectionWorld * cosineOffset + tangentWorld * sineOffset);
            const auto& candidate = samplePlanetarySurfaceWithHint(planetary, probeDirection, triangleHintInOut,
                                                                   nullptr, nullptr, nullptr, true)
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
        foundActive = findNearestActivePlanetaryOceanCell(planetary, observerDirectionWorld, triangleHintInOut,
                                                          selectedOceanInOut, selectedDirectionWorldInOut);
    }
    return foundActive;
}

} // namespace derivean::render::world
