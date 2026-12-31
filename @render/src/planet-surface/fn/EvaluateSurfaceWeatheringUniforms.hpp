#pragma once

#include "math/fn/Smoothstep.hpp"
#include "planet-surface/schema/PlanetSurfaceClockAndExposureState.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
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
#include <optional>

namespace derivean::render::world {

// Evaluates C-infinity circularly windowed soft-minimum basin floor and soft-maximum ridge elevation directly from
// the unified 9-ring ColumnContextClipmapState (zero popping as the observer translates across valleys and plateaus).
inline bool evaluateSmoothLocalClipmapReliefBounds(const sparseSdf::ColumnContextClipmapState& columnContextClipmap,
                                                   double& floorElevationMetersOut, double& reliefSpanMetersOut,
                                                   CachedSurfaceWeatheringReliefBounds* cachedBounds = nullptr,
                                                   std::uint64_t sourceRunIdentity = 0U,
                                                   std::uint64_t reliefBaseRevision = 0U,
                                                   std::uint32_t mutatedSolidRingMask = 0xFFFFFFFFU) noexcept {
    // Prefer Ring 5 (96 m cells, +-6.1 km) for valley-scale relief, falling back to Ring 4 (32 m, +-2 km) or Ring 6.
    constexpr std::array<std::uint32_t, 3U> preferredRingOrder{5U, 4U, 6U};
    std::uint32_t selectedRingIndex = sparseSdf::sparseSdfClipmapRingCount;
    for (const std::uint32_t candidateRingIndex : preferredRingOrder) {
        if (candidateRingIndex < sparseSdf::sparseSdfClipmapRingCount &&
            columnContextClipmap.rings[candidateRingIndex].initialized) {
            selectedRingIndex = candidateRingIndex;
            break;
        }
    }
    if (selectedRingIndex >= sparseSdf::sparseSdfClipmapRingCount ||
        columnContextClipmap.cpuCells.size() < sparseSdf::sparseSdfClipmapTotalCellCount) {
        return false;
    }

    const auto& selectedRing = columnContextClipmap.rings[selectedRingIndex];
    const bool ringMutated = (mutatedSolidRingMask & (1U << selectedRingIndex)) != 0U;
    if (cachedBounds != nullptr && cachedBounds->valid && !ringMutated &&
        cachedBounds->sourceRunIdentity == sourceRunIdentity &&
        cachedBounds->reliefBaseRevision == reliefBaseRevision &&
        cachedBounds->selectedRingIndex == selectedRingIndex && cachedBounds->originCellX == selectedRing.originCellX &&
        cachedBounds->originCellZ == selectedRing.originCellZ) {
        floorElevationMetersOut = cachedBounds->floorElevationMeters;
        reliefSpanMetersOut = cachedBounds->reliefSpanMeters;
        return true;
    }

    constexpr std::uint32_t sideCells = sparseSdf::sparseSdfClipmapRingSide;
    constexpr std::uint32_t sideMask = sideCells - 1U;
    constexpr std::uint32_t sampleStrideCells = 4U;
    constexpr std::uint32_t samplesPerAxis = sideCells / sampleStrideCells;
    constexpr std::size_t maximumSampleCount = static_cast<std::size_t>(samplesPerAxis) * samplesPerAxis;
    constexpr double halfSide = 0.5 * static_cast<double>(sideCells);

    const std::size_t ringCellOffset =
        static_cast<std::size_t>(selectedRingIndex) * sparseSdf::sparseSdfClipmapCellsPerRing;

    std::array<double, maximumSampleCount> sampledElevationsMeters{};
    std::array<double, maximumSampleCount> sampledWeights{};
    std::size_t sampleCount = 0U;
    double minimumElevationMeters = std::numeric_limits<double>::infinity();
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();

    for (std::uint32_t localZ = 2U; localZ < sideCells; localZ += sampleStrideCells) {
        const double normalizedZ = (static_cast<double>(localZ) + 0.5 - halfSide) / halfSide;
        const std::int64_t cellZ = selectedRing.originCellZ + static_cast<std::int64_t>(localZ);
        const std::uint32_t wrappedZ = static_cast<std::uint32_t>(cellZ) & sideMask;
        const std::size_t rowOffset = ringCellOffset + static_cast<std::size_t>(wrappedZ) * sideCells;
        for (std::uint32_t localX = 2U; localX < sideCells; localX += sampleStrideCells) {
            const double normalizedX = (static_cast<double>(localX) + 0.5 - halfSide) / halfSide;
            const double radiusSquared = normalizedX * normalizedX + normalizedZ * normalizedZ;
            if (radiusSquared >= 1.0) {
                continue;
            }
            const double windowFactor = 1.0 - radiusSquared;
            const double radialWeight = windowFactor * windowFactor;
            const std::int64_t cellX = selectedRing.originCellX + static_cast<std::int64_t>(localX);
            const std::uint32_t wrappedX = static_cast<std::uint32_t>(cellX) & sideMask;
            const double elevationMeters =
                static_cast<double>(columnContextClipmap.cpuCells[rowOffset + wrappedX].clipmapSurfaceElevationMeters);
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
    if (cachedBounds != nullptr) {
        cachedBounds->sourceRunIdentity = sourceRunIdentity;
        cachedBounds->reliefBaseRevision = reliefBaseRevision;
        cachedBounds->selectedRingIndex = selectedRingIndex;
        cachedBounds->originCellX = selectedRing.originCellX;
        cachedBounds->originCellZ = selectedRing.originCellZ;
        cachedBounds->floorElevationMeters = floorElevationMetersOut;
        cachedBounds->reliefSpanMeters = reliefSpanMetersOut;
        cachedBounds->valid = true;
    }
    return true;
}

[[nodiscard]] inline std::optional<engine::terrainArchetypes::WorldArchetypeContext>
sampleObserverWorldArchetypeContext(const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
                                    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    if (relief == nullptr || !relief->planetaryCells ||
        !engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        return std::nullopt;
    }

    const double safeRadiusMeters = std::max(planetRadiusMeters, 1.0);
    const glm::dvec3 observerDirectionWorld = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {explorer.chartMeters.x / safeRadiusMeters, 1.0, explorer.chartMeters.y / safeRadiusMeters}));
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    return engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
        *relief, core::Vector3Double{observerDirectionWorld.x, observerDirectionWorld.y, observerDirectionWorld.z},
        safeRadiusMeters, triangleHint);
}

// Evaluates per-frame regional weathering moisture/aridity and height-stratified valley haze parameters from
// authoritative SurfaceRelief climate fields and the unified ColumnContextClipmap:
//   x: climaticMoisture [0..1] (0 in arid desert or vacuum, ~1 in humid temperate basins),
//   y: climaticAridity [0..1] (0 in humid/oceanic climates, ~1 in arid canyon/desert plateaus),
//   z: valleyFloorElevationMeters (C-infinity smooth local basin floor elevation [m]),
//   w: valleyHazeScaleHeightMeters (vertical e-folding scale height [m]; 0.0 disables valley haze).
[[nodiscard]] inline glm::vec4 evaluateSurfaceWeatheringAndValleyHazeParameters(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, float atmospherePressureScale,
    const sparseSdf::ColumnContextClipmapState* columnContextClipmap,
    CachedSurfaceWeatheringReliefBounds* cachedReliefBounds = nullptr,
    std::uint32_t mutatedSolidRingMask = 0xFFFFFFFFU) noexcept {
    const std::optional<engine::terrainArchetypes::WorldArchetypeContext> archetypeContextOptional =
        sampleObserverWorldArchetypeContext(explorer, planetRadiusMeters, relief);
    if (!archetypeContextOptional.has_value()) {
        return glm::vec4{0.0f, 0.0f, 0.0f, 0.0f};
    }
    const engine::terrainArchetypes::WorldArchetypeContext& archetypeContext = *archetypeContextOptional;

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
    if (!(atmosphericGate > 1.0e-4f) || columnContextClipmap == nullptr ||
        !evaluateSmoothLocalClipmapReliefBounds(*columnContextClipmap, floorElevationMeters, reliefSpanMeters,
                                                cachedReliefBounds, relief->sourceRunIdentity, relief->baseRevision,
                                                mutatedSolidRingMask)) {
        return glm::vec4{climaticMoisture, climaticAridity, static_cast<float>(floorElevationMeters), 0.0f};
    }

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
