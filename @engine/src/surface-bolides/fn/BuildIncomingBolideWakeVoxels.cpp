#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/InternalDynamicBolideVoxels.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides {
namespace detail {

double quantizeBolideClusterVoxelEdgeMeters(double rawEdgeMeters) noexcept {
    const double steps = std::max(1.0, std::ceil(rawEdgeMeters / localBolideVoxelMinimumEdgeMeters));
    return steps * localBolideVoxelMinimumEdgeMeters;
}

void appendIncomingBolideWakeVoxelInstances(const ActiveIncomingBolide& bolide,
                                            const glm::dvec3& observerWorldPositionMeters, double leadTimeSeconds,
                                            double preProjectionVisualScale, double maximumProjectedDistanceMeters,
                                            const glm::quat& bodyOrientation,
                                            std::vector<DynamicSurfaceVoxelInstance>& instancesOut) {
    // Strictly zero incandescent plasma wake in vacuum or above the sensible atmospheric ablation layer.
    if (!(bolide.atmosphericPressureScale > 0.0) || !(bolide.surfaceTemperatureKelvin > 550.0)) {
        return;
    }
    const double impactSpeedMetersPerSecond = glm::length(bolide.impactVelocityWorldMetersPerSecond);
    if (!(impactSpeedMetersPerSecond > 1.0e-3)) {
        return;
    }

    const double clampedAtmosphericPressureScale = std::clamp(bolide.atmosphericPressureScale, 0.0, 2.0);
    const double atmosphericPresenceScale = std::clamp(bolide.atmosphericPressureScale / 0.01, 0.0, 1.0);
    const double ablationIntensity =
        simulation::crustalImpacts::evaluateCubicSmoothstep(550.0, 1'400.0, bolide.surfaceTemperatureKelvin) *
        atmosphericPresenceScale;
    if (!(ablationIntensity > 1.0e-3)) {
        return;
    }

    const glm::dvec3 trailDirectionUnit = -bolide.impactVelocityWorldMetersPerSecond / impactSpeedMetersPerSecond;
    const glm::dvec3 referenceAxis =
        std::abs(trailDirectionUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 trailTangentFirst = glm::normalize(glm::cross(referenceAxis, trailDirectionUnit));
    const glm::dvec3 trailTangentSecond = glm::cross(trailDirectionUnit, trailTangentFirst);
    const glm::dvec3 impactNormalUnit = glm::normalize(glm::dvec3{bolide.forecast.impactDirectionUnit.coordinateX,
                                                                  bolide.forecast.impactDirectionUnit.coordinateY,
                                                                  bolide.forecast.impactDirectionUnit.coordinateZ});

    const double pressureLengthFactor = (1.0 + 0.65 * clampedAtmosphericPressureScale) * ablationIntensity;
    const double wakeDurationSeconds = (0.24 + 0.26 * clampedAtmosphericPressureScale) * ablationIntensity;

    const double headDiameterMeters =
        std::max(bolide.forecast.projectileDiameterMeters, localBolideMinimumDiameterMeters);
    double headVoxelEdgeMeters = quantizeBolideClusterVoxelEdgeMeters(headDiameterMeters / 4.2);
    for (const auto& clusterVoxel : bolide.clusterVoxels) {
        headVoxelEdgeMeters = std::max(headVoxelEdgeMeters, static_cast<double>(clusterVoxel.voxelEdgeMeters));
    }

    const double scaledHeadDiameterMeters = headDiameterMeters * preProjectionVisualScale;
    const double scaledHeadRadiusMeters = 0.5 * scaledHeadDiameterMeters;
    const double scaledHeadVoxelEdgeMeters = headVoxelEdgeMeters * preProjectionVisualScale;
    const double nearSheathSpanMeters = 14.0 * scaledHeadDiameterMeters * pressureLengthFactor;
    const double physicalVelocitySpanMeters = std::min(impactSpeedMetersPerSecond * wakeDurationSeconds,
                                                       45.0 * scaledHeadDiameterMeters * pressureLengthFactor);
    const double extraVelocityTailMeters = std::max(0.0, physicalVelocitySpanMeters - nearSheathSpanMeters);

    const double pressureHeatBoostKelvin = (200.0 + 180.0 * clampedAtmosphericPressureScale) * ablationIntensity;
    const double wakeHeadFloorKelvin = bolide.surfaceTemperatureKelvin;
    const double wakeHeadCeilingKelvin = std::max(wakeHeadFloorKelvin, 2'750.0);
    const double wakeHeadTemperatureKelvin = std::clamp(bolide.surfaceTemperatureKelvin + pressureHeatBoostKelvin,
                                                        wakeHeadFloorKelvin, wakeHeadCeilingKelvin);
    const double wakeTailTemperatureKelvin = std::min(
        wakeHeadTemperatureKelvin, 520.0 + (220.0 + 140.0 * clampedAtmosphericPressureScale) * ablationIntensity);
    const double clampedLeadTimeSeconds = std::max(leadTimeSeconds, 0.0);
    const std::size_t activeWakeVoxelCount = std::clamp<std::size_t>(
        static_cast<std::size_t>(std::lround(static_cast<double>(incomingBolideWakeVoxelCount) * ablationIntensity)),
        2U, incomingBolideWakeVoxelCount);

    for (std::size_t wakeSlotIndex = 0U; wakeSlotIndex < activeWakeVoxelCount; ++wakeSlotIndex) {
        const double wakeFraction = static_cast<double>(wakeSlotIndex) / static_cast<double>(activeWakeVoxelCount - 1U);
        const double wakeDistanceMeters = 0.55 * scaledHeadDiameterMeters +
                                          nearSheathSpanMeters * std::pow(wakeFraction, 1.55) +
                                          extraVelocityTailMeters * (wakeFraction * wakeFraction * wakeFraction);

        const double edgeScaleFactor = 0.70 - 0.52 * std::pow(wakeFraction, 0.85);
        const double rawWakeVoxelEdgeMeters = std::max(scaledHeadVoxelEdgeMeters * edgeScaleFactor, 0.05);

        std::uint64_t slotHash = simulation::crustalImpacts::advanceDeterministicImpactHash(
            bolide.forecast.eventIdentifier ^ (static_cast<std::uint64_t>(wakeSlotIndex + 1U) * 0x9E3779B97F4A7C15ULL) ^
            0xA24BAED4963EE407ULL);
        const double baseAngleRadians =
            2.0 * std::numbers::pi * simulation::crustalImpacts::hashToUnitOpenClosedDouble(slotHash);
        slotHash = simulation::crustalImpacts::advanceDeterministicImpactHash(slotHash);
        const double radialWeight = 0.45 + 0.55 * simulation::crustalImpacts::hashToUnitOpenClosedDouble(slotHash);
        const double flowPhaseRadians =
            baseAngleRadians + clampedLeadTimeSeconds * (3.2 + 1.4 * wakeFraction) + wakeFraction * 4.5;
        const double plumeSpreadRadiusMeters =
            scaledHeadRadiusMeters * (0.15 + 0.30 * std::pow(wakeFraction, 0.85)) * radialWeight;
        const glm::dvec3 perpendicularOffsetMeters =
            (trailTangentFirst * std::cos(flowPhaseRadians) + trailTangentSecond * std::sin(flowPhaseRadians)) *
            plumeSpreadRadiusMeters;

        glm::dvec3 wakeWorldPositionMeters =
            bolide.currentWorldPositionMeters + trailDirectionUnit * wakeDistanceMeters + perpendicularOffsetMeters;
        const double heightAboveImpactGroundMeters =
            glm::dot(wakeWorldPositionMeters - bolide.impactGroundWorldPositionMeters, impactNormalUnit);
        const double minimumGroundClearanceMeters = 0.5 * rawWakeVoxelEdgeMeters;
        if (heightAboveImpactGroundMeters < minimumGroundClearanceMeters) {
            wakeWorldPositionMeters +=
                impactNormalUnit * (minimumGroundClearanceMeters - heightAboveImpactGroundMeters);
        }

        const glm::dvec3 observerToWake = wakeWorldPositionMeters - observerWorldPositionMeters;
        const double wakeObserverDistanceMeters = glm::length(observerToWake);
        double renderedWakeEdgeMeters = rawWakeVoxelEdgeMeters;
        if (wakeObserverDistanceMeters > maximumProjectedDistanceMeters && wakeObserverDistanceMeters > 1.0) {
            const double wakeProjectionRatio = maximumProjectedDistanceMeters / wakeObserverDistanceMeters;
            wakeWorldPositionMeters = observerWorldPositionMeters + observerToWake * wakeProjectionRatio;
            renderedWakeEdgeMeters *= wakeProjectionRatio;
        }

        const double wakeTemperatureKelvin =
            wakeHeadTemperatureKelvin -
            (wakeHeadTemperatureKelvin - wakeTailTemperatureKelvin) * std::pow(wakeFraction, 0.78);
        const glm::vec3 wakeMatteAlbedoRgb = glm::mix(bolide.voxelMatteAlbedoRgb, glm::vec3{0.08f, 0.07f, 0.065f},
                                                      static_cast<float>(0.35 + 0.55 * wakeFraction));

        instancesOut.push_back(DynamicSurfaceVoxelInstance{
            .worldPositionMeters = wakeWorldPositionMeters,
            .worldOrientation = bodyOrientation,
            .voxelEdgeMeters = static_cast<float>(renderedWakeEdgeMeters),
            .matteAlbedoRgb = wakeMatteAlbedoRgb,
            .temperatureKelvin = static_cast<float>(wakeTemperatureKelvin),
            .materialSeed = static_cast<std::uint32_t>(slotHash & 0xFFFFFFFFULL),
        });
    }
}

} // namespace detail

std::vector<BolideClusterVoxelOffset> buildBolideClusterVoxels(std::uint64_t seed, double projectileDiameterMeters) {
    const double safeDiameter = std::max(projectileDiameterMeters, localBolideMinimumDiameterMeters);
    const double voxelEdgeMeters = detail::quantizeBolideClusterVoxelEdgeMeters(safeDiameter / 4.2);
    const double semiAxisFirst = 0.52 * safeDiameter;
    const double semiAxisSecond = 0.44 * safeDiameter;
    const double semiAxisThird = 0.38 * safeDiameter;
    const int halfSpanCells = std::clamp(static_cast<int>(std::ceil(semiAxisFirst / voxelEdgeMeters)), 1, 3);

    std::uint64_t hashState = simulation::crustalImpacts::advanceDeterministicImpactHash(seed ^ 0x4CF5AD432745937FULL);
    std::vector<BolideClusterVoxelOffset> voxels;
    voxels.reserve(64U);

    for (int offsetZ = -halfSpanCells; offsetZ <= halfSpanCells; ++offsetZ) {
        for (int offsetY = -halfSpanCells; offsetY <= halfSpanCells; ++offsetY) {
            for (int offsetX = -halfSpanCells; offsetX <= halfSpanCells; ++offsetX) {
                const double localX = static_cast<double>(offsetX) * voxelEdgeMeters;
                const double localY = static_cast<double>(offsetY) * voxelEdgeMeters;
                const double localZ = static_cast<double>(offsetZ) * voxelEdgeMeters;
                const double normalizedSquared = (localX * localX) / (semiAxisFirst * semiAxisFirst) +
                                                 (localY * localY) / (semiAxisSecond * semiAxisSecond) +
                                                 (localZ * localZ) / (semiAxisThird * semiAxisThird);
                hashState = simulation::crustalImpacts::advanceDeterministicImpactHash(hashState);
                const double surfaceJitter =
                    0.72 + 0.42 * simulation::crustalImpacts::hashToUnitOpenClosedDouble(hashState);
                if (normalizedSquared <= surfaceJitter) {
                    voxels.push_back(BolideClusterVoxelOffset{
                        .localOffsetMeters = {static_cast<float>(localX), static_cast<float>(localY),
                                              static_cast<float>(localZ)},
                        .voxelEdgeMeters = static_cast<float>(voxelEdgeMeters),
                        .materialSeed = static_cast<std::uint32_t>(hashState & 0xFFFFFFFFULL),
                    });
                }
            }
        }
    }

    if (voxels.size() < 8U) {
        voxels.clear();
        const float halfStep = 0.5f * static_cast<float>(voxelEdgeMeters);
        for (std::uint32_t cornerIndex = 0U; cornerIndex < 8U; ++cornerIndex) {
            hashState = simulation::crustalImpacts::advanceDeterministicImpactHash(hashState);
            voxels.push_back(BolideClusterVoxelOffset{
                .localOffsetMeters = {(cornerIndex & 1U) != 0U ? halfStep : -halfStep,
                                      (cornerIndex & 2U) != 0U ? halfStep : -halfStep,
                                      (cornerIndex & 4U) != 0U ? halfStep : -halfStep},
                .voxelEdgeMeters = static_cast<float>(voxelEdgeMeters),
                .materialSeed = static_cast<std::uint32_t>(hashState & 0xFFFFFFFFULL),
            });
        }
    }
    if (voxels.size() > 64U) {
        std::ranges::sort(voxels,
                          [](const BolideClusterVoxelOffset& left, const BolideClusterVoxelOffset& right) noexcept {
                              return glm::dot(left.localOffsetMeters, left.localOffsetMeters) <
                                     glm::dot(right.localOffsetMeters, right.localOffsetMeters);
                          });
        voxels.resize(64U);
    }
    return voxels;
}

} // namespace derivean::engine::surfaceBolides
