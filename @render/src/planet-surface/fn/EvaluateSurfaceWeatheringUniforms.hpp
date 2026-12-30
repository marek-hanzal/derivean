#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/schema/SurfaceClipmapRingState.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec4.hpp>
#include <limits>

namespace derivean::render::world {

// Decodes an IEEE-754 binary16 half-precision scalar stored in SurfaceClipmapRingState::texelsHalfFloat.
[[nodiscard]] inline float decodeHalfPrecisionBitsToFloat(std::uint16_t halfBits) noexcept {
    const std::uint32_t signBit = (static_cast<std::uint32_t>(halfBits) >> 15U) & 0x1U;
    const std::uint32_t exponentBits = (static_cast<std::uint32_t>(halfBits) >> 10U) & 0x1FU;
    const std::uint32_t mantissaBits = static_cast<std::uint32_t>(halfBits) & 0x3FFU;
    float magnitude = 0.0f;
    if (exponentBits == 0U) {
        magnitude = std::ldexp(static_cast<float>(mantissaBits), -24);
    } else if (exponentBits == 31U) {
        return 0.0f;
    } else {
        magnitude = std::ldexp(static_cast<float>(1024U + mantissaBits), static_cast<int>(exponentBits) - 25);
    }
    return signBit != 0U ? -magnitude : magnitude;
}

// Evaluates C-infinity circularly windowed soft-minimum basin floor and soft-maximum ridge elevation from an
// initialized toroidal clipmap ring (zero popping as the observer translates across valleys and plateaus).
inline bool evaluateSmoothLocalClipmapReliefBounds(
    const std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& clipmapRings, double& floorElevationMetersOut,
    double& reliefSpanMetersOut) noexcept {
    constexpr std::array<std::size_t, 3U> preferredRingOrder{1U, 2U, 0U};
    const SurfaceClipmapRingState* selectedRing = nullptr;
    for (const std::size_t ringIndex : preferredRingOrder) {
        const SurfaceClipmapRingState& candidateRing = clipmapRings[ringIndex];
        if (candidateRing.initialized && !candidateRing.texelsHalfFloat.empty()) {
            selectedRing = &candidateRing;
            break;
        }
    }
    if (selectedRing == nullptr) {
        return false;
    }

    constexpr std::uint32_t sampleStrideTexels = 4U;
    constexpr std::uint32_t samplesPerAxis = surfaceClipmapResolution / sampleStrideTexels;
    constexpr std::size_t maximumSampleCount = static_cast<std::size_t>(samplesPerAxis) * samplesPerAxis;
    constexpr std::size_t channelsPerTexel = 4U;
    constexpr double halfResolution = 0.5 * static_cast<double>(surfaceClipmapResolution);

    std::array<double, maximumSampleCount> sampledElevationsMeters{};
    std::array<double, maximumSampleCount> sampledWeights{};
    std::size_t sampleCount = 0U;
    double minimumElevationMeters = std::numeric_limits<double>::infinity();
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();

    for (std::uint32_t localY = 2U; localY < surfaceClipmapResolution; localY += sampleStrideTexels) {
        const double normalizedY = (static_cast<double>(localY) + 0.5 - halfResolution) / halfResolution;
        const std::int64_t gridY = selectedRing->originGridY + static_cast<std::int64_t>(localY);
        const std::uint32_t texelY = static_cast<std::uint32_t>(gridY) & surfaceClipmapResolutionMask;
        const std::size_t rowOffset = static_cast<std::size_t>(texelY) * surfaceClipmapResolution * channelsPerTexel;
        for (std::uint32_t localX = 2U; localX < surfaceClipmapResolution; localX += sampleStrideTexels) {
            const double normalizedX = (static_cast<double>(localX) + 0.5 - halfResolution) / halfResolution;
            const double radiusSquared = normalizedX * normalizedX + normalizedY * normalizedY;
            if (radiusSquared >= 1.0) {
                continue;
            }
            const double windowFactor = 1.0 - radiusSquared;
            const double radialWeight = windowFactor * windowFactor;
            const std::int64_t gridX = selectedRing->originGridX + static_cast<std::int64_t>(localX);
            const std::uint32_t texelX = static_cast<std::uint32_t>(gridX) & surfaceClipmapResolutionMask;
            const std::uint16_t relativeHeightHalf =
                selectedRing->texelsHalfFloat[rowOffset + static_cast<std::size_t>(texelX) * channelsPerTexel];
            const double elevationMeters = selectedRing->baseElevationMeters +
                                           static_cast<double>(decodeHalfPrecisionBitsToFloat(relativeHeightHalf));
            if (!std::isfinite(elevationMeters)) {
                continue;
            }
            sampledElevationsMeters[sampleCount] = elevationMeters;
            sampledWeights[sampleCount] = radialWeight;
            ++sampleCount;
            minimumElevationMeters = std::min(minimumElevationMeters, elevationMeters);
            maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
        }
    }
    if (sampleCount == 0U || !std::isfinite(minimumElevationMeters) || !std::isfinite(maximumElevationMeters)) {
        return false;
    }

    constexpr double softExtremumTemperatureMeters = 42.0;
    double weightSum = 0.0;
    double softMinimumSum = 0.0;
    double softMaximumSum = 0.0;
    for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const double weight = sampledWeights[sampleIndex];
        const double elevationMeters = sampledElevationsMeters[sampleIndex];
        weightSum += weight;
        softMinimumSum +=
            weight * std::exp(-(elevationMeters - minimumElevationMeters) / softExtremumTemperatureMeters);
        softMaximumSum += weight * std::exp((elevationMeters - maximumElevationMeters) / softExtremumTemperatureMeters);
    }
    if (!(weightSum > 1.0e-8)) {
        return false;
    }
    const double softFloorElevationMeters =
        minimumElevationMeters -
        softExtremumTemperatureMeters * std::log(std::max(softMinimumSum / weightSum, 1.0e-12));
    const double softRidgeElevationMeters =
        maximumElevationMeters +
        softExtremumTemperatureMeters * std::log(std::max(softMaximumSum / weightSum, 1.0e-12));
    floorElevationMetersOut = std::min(softFloorElevationMeters, softRidgeElevationMeters);
    reliefSpanMetersOut = std::max(softRidgeElevationMeters - floorElevationMetersOut, 0.0);
    return true;
}

// Evaluates per-frame regional weathering moisture/aridity and height-stratified valley haze parameters from
// authoritative SurfaceRelief climate fields and the local toroidal elevation clipmap:
//   x: climaticMoisture [0..1] (0 in arid desert or vacuum, ~1 in humid temperate basins),
//   y: climaticAridity [0..1] (0 in humid/oceanic climates, ~1 in arid canyon/desert plateaus),
//   z: valleyFloorElevationMeters (C-infinity smooth local basin floor elevation [m]),
//   w: valleyHazeScaleHeightMeters (vertical e-folding scale height [m]; 0.0 disables valley haze).
[[nodiscard]] inline glm::vec4 evaluateSurfaceWeatheringAndValleyHazeParameters(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, float atmospherePressureScale,
    const std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& clipmapRings) noexcept {
    if (relief == nullptr || !relief->planetaryCells ||
        !engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        return glm::vec4{0.0f, 0.0f, 0.0f, 0.0f};
    }

    const double safeRadiusMeters = std::max(planetRadiusMeters, 1.0);
    const glm::dvec3 observerDirectionWorld = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {explorer.chartMeters.x / safeRadiusMeters, 1.0, explorer.chartMeters.y / safeRadiusMeters}));
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    const engine::terrainArchetypes::WorldArchetypeContext archetypeContext =
        engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
            *relief, core::Vector3Double{observerDirectionWorld.x, observerDirectionWorld.y, observerDirectionWorld.z},
            safeRadiusMeters, triangleHint);

    const float atmosphericGate = static_cast<float>(
        simulation::math::evaluateSmoothStep(0.0, 0.25, static_cast<double>(atmospherePressureScale)));
    const double sanitizedAridityIndex =
        std::isfinite(archetypeContext.budykoAridityIndex) ? std::max(archetypeContext.budykoAridityIndex, 0.0) : 1.0;
    const float rawClimaticMoisture =
        static_cast<float>(1.0 - simulation::math::evaluateSmoothStep(0.70, 2.25, sanitizedAridityIndex));
    const float rawClimaticAridity =
        static_cast<float>(simulation::math::evaluateSmoothStep(1.20, 2.35, sanitizedAridityIndex));
    const float climaticMoisture = std::clamp(rawClimaticMoisture * atmosphericGate, 0.0f, 1.0f);
    const float climaticAridity = std::clamp(rawClimaticAridity * atmosphericGate, 0.0f, 1.0f);

    double floorElevationMeters = archetypeContext.elevationMeters;
    double reliefSpanMeters = 0.0;
    if (!(atmosphericGate > 1.0e-4f) ||
        !evaluateSmoothLocalClipmapReliefBounds(clipmapRings, floorElevationMeters, reliefSpanMeters)) {
        return glm::vec4{climaticMoisture, climaticAridity, static_cast<float>(floorElevationMeters), 0.0f};
    }

    // Require genuine incised valley/canyon/mountain topographic relief so flat open oceans never accumulate valley
    // mist.
    const double reliefActivation = simulation::math::evaluateSmoothStep(45.0, 240.0, reliefSpanMeters);
    const double rawScaleHeightMeters = std::clamp(0.40 * reliefSpanMeters, 95.0, 320.0);
    const float valleyHazeScaleHeightMeters =
        reliefActivation > 1.0e-3 ? static_cast<float>(rawScaleHeightMeters * reliefActivation) : 0.0f;
    return glm::vec4{
        climaticMoisture,
        climaticAridity,
        static_cast<float>(floorElevationMeters),
        valleyHazeScaleHeightMeters,
    };
}

} // namespace derivean::render::world
