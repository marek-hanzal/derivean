#include "ballistic-voxels/fn/FitBallisticTalusTrajectory.hpp"

#include "ballistic-voxels/fn/EvaluateRadiativeVoxelCooling.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::ballisticVoxels {

glm::dvec3 computeExactBallisticLaunchVelocity(const glm::dvec3& launchWorldPositionMeters,
                                               const glm::dvec3& targetWorldPositionMeters,
                                               const glm::dvec3& gravityAccelerationWorldMetersPerSecondSquared,
                                               double flightDurationSeconds) noexcept {
    const double safeFlightDurationSeconds = std::max(flightDurationSeconds, 1.0e-6);
    const glm::dvec3 displacementMeters = targetWorldPositionMeters - launchWorldPositionMeters;
    return displacementMeters / safeFlightDurationSeconds -
           0.5 * gravityAccelerationWorldMetersPerSecondSquared * safeFlightDurationSeconds;
}

BallisticTalusTrajectoryFit fitUpwardBallisticTalusTrajectory(
    const glm::dvec3& launchWorldPositionMeters, const glm::dvec3& targetWorldPositionMeters,
    const glm::dvec3& chartUpUnit, const glm::dvec3& gravityAccelerationWorldMetersPerSecondSquared,
    double surfaceGravityMetersPerSecondSquared, double rawVerticalSpeedMetersPerSecond,
    double minimumFlightDurationSeconds, double maximumFlightDurationSeconds) noexcept {
    const double safeGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const glm::dvec3 displacementMeters = targetWorldPositionMeters - launchWorldPositionMeters;
    const double verticalDisplacementMeters = glm::dot(displacementMeters, chartUpUnit);
    const double minimumVerticalSpeedMetersPerSecond =
        std::sqrt(2.0 * safeGravityMetersPerSecondSquared * std::max(verticalDisplacementMeters, 0.0) + 12.0);
    const double effectiveVerticalSpeedMetersPerSecond =
        std::max(rawVerticalSpeedMetersPerSecond, minimumVerticalSpeedMetersPerSecond);
    const double quadraticDiscriminant =
        std::max(effectiveVerticalSpeedMetersPerSecond * effectiveVerticalSpeedMetersPerSecond -
                     2.0 * safeGravityMetersPerSecondSquared * verticalDisplacementMeters,
                 0.0);
    const double flightDurationSeconds = std::clamp(
        (effectiveVerticalSpeedMetersPerSecond + std::sqrt(quadraticDiscriminant)) / safeGravityMetersPerSecondSquared,
        minimumFlightDurationSeconds, maximumFlightDurationSeconds);
    return BallisticTalusTrajectoryFit{
        .launchVelocityWorldMetersPerSecond =
            computeExactBallisticLaunchVelocity(launchWorldPositionMeters, targetWorldPositionMeters,
                                                gravityAccelerationWorldMetersPerSecondSquared, flightDurationSeconds),
        .flightDurationSeconds = flightDurationSeconds,
    };
}

BallisticTalusTrajectoryFit fitCliffDropBallisticTalusTrajectory(
    const glm::dvec3& launchWorldPositionMeters, const glm::dvec3& targetWorldPositionMeters,
    const glm::dvec3& chartUpUnit, const glm::dvec3& gravityAccelerationWorldMetersPerSecondSquared,
    double surfaceGravityMetersPerSecondSquared, double staggerDurationOffsetSeconds,
    double minimumFlightDurationSeconds, double maximumFlightDurationSeconds) noexcept {
    const double safeGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const glm::dvec3 displacementMeters = targetWorldPositionMeters - launchWorldPositionMeters;
    const double verticalDropMeters = std::max(0.5, -glm::dot(displacementMeters, chartUpUnit));
    const double flightDurationSeconds = std::clamp(
        std::sqrt((2.0 * verticalDropMeters) / safeGravityMetersPerSecondSquared) + staggerDurationOffsetSeconds,
        minimumFlightDurationSeconds, maximumFlightDurationSeconds);
    return BallisticTalusTrajectoryFit{
        .launchVelocityWorldMetersPerSecond =
            computeExactBallisticLaunchVelocity(launchWorldPositionMeters, targetWorldPositionMeters,
                                                gravityAccelerationWorldMetersPerSecondSquared, flightDurationSeconds),
        .flightDurationSeconds = flightDurationSeconds,
    };
}

ActiveBallisticVoxel buildScheduledBallisticTalusVoxel(const ScheduledBallisticTalusVoxelInputs& inputs) noexcept {
    const double coolingCoefficient = computeDiffusionLimitedVoxelRadiativeCoolingCoefficient(
        inputs.voxelEdgeMeters, inputs.radiativeEmissivity, inputs.densityKilogramsPerCubicMeter,
        inputs.specificHeatJoulesPerKilogramKelvin, inputs.trajectory.flightDurationSeconds);
    return ActiveBallisticVoxel{
        .launchTimestamp = inputs.launchTimestamp,
        .sourceImpactTimestamp = inputs.sourceImpactTimestamp,
        .launchWorldPositionMeters = inputs.launchWorldPositionMeters,
        .launchVelocityWorldMetersPerSecond = inputs.trajectory.launchVelocityWorldMetersPerSecond,
        .gravityAccelerationWorldMetersPerSecondSquared = inputs.gravityAccelerationWorldMetersPerSecondSquared,
        .targetWorldPositionMeters = inputs.targetWorldPositionMeters,
        .worldPositionMeters = inputs.launchWorldPositionMeters,
        .worldVelocityMetersPerSecond = inputs.trajectory.launchVelocityWorldMetersPerSecond,
        .chartUpUnit = inputs.chartUpUnit,
        .chartEastUnit = inputs.chartEastUnit,
        .chartSouthUnit = inputs.chartSouthUnit,
        .voxelGridOrientation = inputs.voxelGridOrientation,
        .voxelEdgeMeters = inputs.voxelEdgeMeters,
        .densityKilogramsPerCubicMeter = inputs.densityKilogramsPerCubicMeter,
        .specificHeatJoulesPerKilogramKelvin = inputs.specificHeatJoulesPerKilogramKelvin,
        .radiativeEmissivity = inputs.radiativeEmissivity,
        .initialTemperatureKelvin = inputs.initialTemperatureKelvin,
        .temperatureKelvin = inputs.initialTemperatureKelvin,
        .ambientTemperatureKelvin = inputs.ambientTemperatureKelvin,
        .radiativeCoolingRateCoefficient = coolingCoefficient,
        .matteAlbedoRgb = inputs.matteAlbedoRgb,
        .launchDelaySeconds = inputs.launchDelaySeconds,
        .ageSeconds = -inputs.launchDelaySeconds,
        .flightDurationSeconds = inputs.trajectory.flightDurationSeconds,
        .maximumLifetimeSeconds = inputs.trajectory.flightDurationSeconds,
        .targetBaseCellX = inputs.targetBaseCellX,
        .targetBaseCellY = inputs.targetBaseCellY,
        .targetSpanCells = inputs.targetSpanCells,
        .targetCellAddedHeightMeters = inputs.targetCellAddedHeightMeters,
        .physicalVolumeCubicMeters = inputs.physicalVolumeCubicMeters,
        .materialSeed = inputs.materialSeed,
        .secondaryMatteAlbedoRgb = inputs.secondaryMatteAlbedoRgb,
        .secondaryInitialTemperatureKelvin = inputs.secondaryInitialTemperatureKelvin,
        .secondaryTemperatureKelvin = inputs.secondaryInitialTemperatureKelvin,
        .pendingLiquidAbsorption = inputs.pendingLiquidAbsorption,
        .isMacroStreamEvent = inputs.isMacroStreamEvent,
    };
}

} // namespace derivean::engine::ballisticVoxels
