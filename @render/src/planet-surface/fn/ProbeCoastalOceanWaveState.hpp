#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

inline constexpr float minimumActiveOceanWaveHeightMeters = 1.0e-4f;
inline constexpr float minimumActiveOceanWavePeriodSeconds = 0.1f;
inline constexpr double offshoreOceanProbeDepthThresholdMeters = 5.0;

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

// Probes forward and lateral coastal ocean rings (500 m and 4000 m) when the observer stands on dry land or shallow
// surf so coastal viewpoints retain authoritative far-field ocean waves toward the horizon.
[[nodiscard]] inline bool probeCoastalOceanWaveDirections(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& observerDirectionWorld, double safeRadiusMeters, std::uint32_t& triangleHintInOut,
    engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& selectedOceanInOut,
    glm::dvec3& selectedDirectionWorldInOut) noexcept {
    using namespace engine::surfaceExplorer;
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
    constexpr std::array<double, 2U> probeDistancesMeters{{500.0, 4000.0}};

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
    return foundActive;
}

} // namespace derivean::render::world
