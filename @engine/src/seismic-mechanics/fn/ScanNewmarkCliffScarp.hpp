#pragma once

#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::seismicMechanics {

struct UnstableCliffScarpCandidate {
    bool found = false;
    double excessAccelerationRatio = 0.0;
    double slopeDegrees = 0.0;
    double lipElevationMeters = 0.0;
    glm::dvec2 lipChartMeters{0.0, 0.0};
    glm::dvec2 downslopeUnit{1.0, 0.0};
    glm::vec3 matteAlbedoRgb{0.14f, 0.13f, 0.12f};
    float surfaceTemperatureKelvin = 290.0f;
};

[[nodiscard]] inline UnstableCliffScarpCandidate scanNearestUnstableNewmarkScarp(
    const surfaceExplorer::SurfaceExplorer& chartAnchor, glm::dvec2 searchCenterChart, double searchRadiusMeters,
    double accelerationRatio, double weakenedFriction, double effectiveOutcropCohesionPascals,
    double rockDensityKilogramsPerCubicMeter, double surfaceGravityMetersPerSecondSquared, double planetRadiusMeters,
    const surfaceExplorer::SurfaceRelief& relief) noexcept {
    UnstableCliffScarpCandidate best{};
    const double minimumSlopeRadians = newmarkMinimumCliffSlopeDegrees * std::numbers::pi / 180.0;
    constexpr double scanStepMeters = 2.0;
    const int scanHalfSteps = std::clamp(static_cast<int>(std::floor(searchRadiusMeters / scanStepMeters)), 4, 36);
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;

    const auto sampleRelief = [&](glm::dvec2 chartMeters, glm::vec3& albedoOut,
                                  float& temperatureKelvinOut) noexcept -> double {
        const glm::dvec3 direction = surfaceBolides::computeChartPointUnitDirection(
            chartAnchor.east, chartAnchor.up, chartAnchor.south, chartMeters, planetRadiusMeters);
        const auto sample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, direction, triangleHint);
        albedoOut = sample.matteAlbedoRgb;
        temperatureKelvinOut = sample.surfaceTemperatureKelvin;
        return surfaceExplorer::surfaceVoxelColumnElevationMeters(sample.column);
    };

    for (int stepY = -scanHalfSteps; stepY <= scanHalfSteps; ++stepY) {
        for (int stepX = -scanHalfSteps; stepX <= scanHalfSteps; ++stepX) {
            const glm::dvec2 offset{static_cast<double>(stepX) * scanStepMeters,
                                    static_cast<double>(stepY) * scanStepMeters};
            if (glm::length(offset) > searchRadiusMeters) {
                continue;
            }
            const glm::dvec2 probe = searchCenterChart + offset;
            glm::vec3 probeAlbedo{};
            float probeTemperatureKelvin = 290.0f;
            const double centerHeight = sampleRelief(probe, probeAlbedo, probeTemperatureKelvin);
            if (probeTemperatureKelvin > 1150.0f) {
                continue;
            }
            glm::vec3 unusedAlbedo{};
            float unusedTemperatureKelvin = 0.0f;
            const double heightEast = sampleRelief(probe + glm::dvec2{1.5, 0.0}, unusedAlbedo, unusedTemperatureKelvin);
            const double heightWest = sampleRelief(probe - glm::dvec2{1.5, 0.0}, unusedAlbedo, unusedTemperatureKelvin);
            const double heightSouth =
                sampleRelief(probe + glm::dvec2{0.0, 1.5}, unusedAlbedo, unusedTemperatureKelvin);
            const double heightNorth =
                sampleRelief(probe - glm::dvec2{0.0, 1.5}, unusedAlbedo, unusedTemperatureKelvin);
            const glm::dvec2 gradient{(heightEast - heightWest) / 3.0, (heightSouth - heightNorth) / 3.0};
            const double slopeMagnitude = glm::length(gradient);
            const double slopeRadians = std::atan(slopeMagnitude);
            if (slopeRadians < minimumSlopeRadians) {
                continue;
            }
            const glm::dvec2 downslope = -gradient / slopeMagnitude;
            const double toeCheckHeight = sampleRelief(probe + downslope * 6.0, unusedAlbedo, unusedTemperatureKelvin);
            const double cliffReliefMeters = centerHeight - toeCheckHeight;
            if (cliffReliefMeters < newmarkMinimumCliffReliefMeters) {
                continue;
            }
            const double slabThicknessMeters = std::clamp(0.45 * cliffReliefMeters, 1.5, 3.0);
            const double criticalRatio = computeNewmarkCriticalAccelerationRatio(
                slopeRadians, weakenedFriction, effectiveOutcropCohesionPascals, rockDensityKilogramsPerCubicMeter,
                surfaceGravityMetersPerSecondSquared, slabThicknessMeters);
            const double excessRatio = accelerationRatio - criticalRatio;
            if (excessRatio <= best.excessAccelerationRatio) {
                continue;
            }
            best = UnstableCliffScarpCandidate{
                .found = true,
                .excessAccelerationRatio = excessRatio,
                .slopeDegrees = slopeRadians * 180.0 / std::numbers::pi,
                .lipElevationMeters = centerHeight,
                .lipChartMeters = probe,
                .downslopeUnit = downslope,
                .matteAlbedoRgb = probeAlbedo,
                .surfaceTemperatureKelvin = probeTemperatureKelvin,
            };
        }
    }
    return best;
}

inline void buildRockfallCarveHashIndex(PersistentRockfallCarveEdit& carve) {
    carve.cellHashSlots.clear();
    carve.occupiedBlockKeys.clear();
    if (carve.columns.empty()) {
        return;
    }
    const std::size_t slotCount = std::max<std::size_t>(std::bit_ceil(carve.columns.size() * 2U + 1U), 16U);
    carve.cellHashSlots.assign(slotCount, surfaceBolides::invalidDepositedVoxelColumnIndex);
    const std::size_t slotMask = slotCount - 1U;
    for (std::size_t columnIndex = 0U; columnIndex < carve.columns.size(); ++columnIndex) {
        const auto& column = carve.columns[columnIndex];
        std::size_t slot = static_cast<std::size_t>(surfaceBolides::hashDepositedVoxelCoordinateKey(
                               surfaceBolides::packDepositedVoxelCoordinateKey(column.cellX, column.cellY))) &
                           slotMask;
        while (carve.cellHashSlots[slot] != surfaceBolides::invalidDepositedVoxelColumnIndex) {
            slot = (slot + 1U) & slotMask;
        }
        carve.cellHashSlots[slot] = static_cast<std::uint32_t>(columnIndex);
        const std::uint64_t blockKey = surfaceBolides::packDepositedVoxelCoordinateKey(
            surfaceBolides::computeDepositedVoxelBlockIndex(column.cellX),
            surfaceBolides::computeDepositedVoxelBlockIndex(column.cellY));
        if (std::ranges::find(carve.occupiedBlockKeys, blockKey) == carve.occupiedBlockKeys.end()) {
            carve.occupiedBlockKeys.push_back(blockKey);
        }
    }
}

template <typename HeightMap>
inline void finalizeRockfallCarveAndDustPlume(PersistentRockfallCarveEdit& carve, VolumetricPlumeInstance& dustPlumeOut,
                                              const HeightMap& carvedCellHeights,
                                              const surfaceExplorer::SurfaceExplorer& chartAnchor,
                                              const UnstableCliffScarpCandidate& scarp, std::uint64_t eventIdentifier,
                                              double safeRadius, double safeGravity, double atmosphericPressureScale,
                                              double totalCarvedVolumeCubicMeters) {
    const glm::vec3 exposedScarAlbedo = glm::clamp(scarp.matteAlbedoRgb * 0.78f, glm::vec3{0.05f}, glm::vec3{0.30f});
    carve.columns.reserve(carvedCellHeights.size());
    for (const auto& [packedKey, removedHeight] : carvedCellHeights) {
        const float removedFloat = static_cast<float>(removedHeight);
        carve.maximumRemovedHeightMeters = std::max(carve.maximumRemovedHeightMeters, removedFloat);
        carve.columns.push_back(RockfallCarvedVoxelColumn{
            .cellX = surfaceBolides::unpackDepositedVoxelCoordinateX(packedKey),
            .cellY = surfaceBolides::unpackDepositedVoxelCoordinateY(packedKey),
            .removedHeightMeters = removedFloat,
            .exposedBedrockMatteAlbedoRgb = exposedScarAlbedo,
        });
    }
    carve.totalCarvedVolumeCubicMeters = totalCarvedVolumeCubicMeters;
    const glm::dvec2 carveCenterChart =
        0.5 * (surfaceBolides::computeDepositedVoxelFootprintCenterMeters(carve.minimumCellX, carve.minimumCellY, 1U) +
               surfaceBolides::computeDepositedVoxelFootprintCenterMeters(carve.maximumCellX, carve.maximumCellY, 1U));
    const glm::dvec3 carveCenterUnit = surfaceBolides::computeChartPointUnitDirection(
        chartAnchor.east, chartAnchor.up, chartAnchor.south, carveCenterChart, safeRadius);
    carve.boundingCenterDirection = {carveCenterUnit.x, carveCenterUnit.y, carveCenterUnit.z};
    carve.boundingRadiusMeters = 0.5 *
                                     std::hypot(static_cast<double>(carve.maximumCellX - carve.minimumCellX + 2),
                                                static_cast<double>(carve.maximumCellY - carve.minimumCellY + 2)) *
                                     surfaceBolides::depositedVoxelCellSizeMeters +
                                 2.0;
    carve.minimumNormalDot = std::cos(std::min(carve.boundingRadiusMeters / safeRadius, std::numbers::pi));
    buildRockfallCarveHashIndex(carve);

    const glm::dvec2 plumeChart = scarp.lipChartMeters + scarp.downslopeUnit * 4.5;
    const glm::dvec3 plumeUnit = surfaceBolides::computeChartPointUnitDirection(
        chartAnchor.east, chartAnchor.up, chartAnchor.south, plumeChart, safeRadius);
    dustPlumeOut = VolumetricPlumeInstance{
        .worldCenterMeters = plumeUnit * (safeRadius + scarp.lipElevationMeters - 1.5),
        .localUpUnit = chartAnchor.up,
        .localEastUnit = chartAnchor.east,
        .localSouthUnit = chartAnchor.south,
        .plumeKind = VolumetricPlumeKind::RockfallDustCloud,
        .totalLifetimeSeconds = 6.0f,
        .characteristicRadiusMeters = 10.5f,
        .characteristicHeightMeters = 11.5f,
        .surfaceGravityMetersPerSecondSquared = static_cast<float>(safeGravity),
        .atmosphericPressureScale = static_cast<float>(std::max(atmosphericPressureScale, 0.0)),
        .dustDensityScale = 1.15f,
        .dustMatteAlbedoRgb = glm::clamp(scarp.matteAlbedoRgb * 1.08f, glm::vec3{0.08f}, glm::vec3{0.34f}),
        .randomSeed = static_cast<std::uint32_t>(eventIdentifier & 0xFFFFFFFFULL),
    };
}

} // namespace derivean::engine::seismicMechanics
