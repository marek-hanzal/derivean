#pragma once

#include "ballistic-voxels/fn/EvaluateRadiativeVoxelCooling.hpp"
#include "ballistic-voxels/schema/ActiveBallisticVoxel.hpp"
#include "ballistic-voxels/schema/LandedLiquidVoxelPacket.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::ballisticVoxels {

enum class BallisticVoxelFlightPhase : std::uint8_t {
    PendingLaunch = 0U,
    InFlight = 1U,
    Landed = 2U,
};

// Advances one ballistic voxel in closed form along its pre-targeted gravitational parabola and integrates exact
// Stefan-Boltzmann radiative cooling with zero flight-time terrain queries.
[[nodiscard]] inline BallisticVoxelFlightPhase advanceBallisticVoxelFlightAndCooling(
    ActiveBallisticVoxel& voxel, const liveSurfaceTime::ExactLiveSurfaceTimestamp& evaluationTimestamp) noexcept {
    const double elapsedSinceLaunchSeconds =
        liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(evaluationTimestamp, voxel.launchTimestamp);
    if (elapsedSinceLaunchSeconds < 0.0) {
        voxel.ageSeconds = elapsedSinceLaunchSeconds;
        voxel.worldPositionMeters = voxel.launchWorldPositionMeters;
        voxel.worldVelocityMetersPerSecond = voxel.launchVelocityWorldMetersPerSecond;
        voxel.temperatureKelvin = voxel.initialTemperatureKelvin;
        if (voxel.secondaryInitialTemperatureKelvin > 0.0f) {
            voxel.secondaryTemperatureKelvin = voxel.secondaryInitialTemperatureKelvin;
        }
        return BallisticVoxelFlightPhase::PendingLaunch;
    }

    voxel.ageSeconds = elapsedSinceLaunchSeconds;
    const double clampedFlightSeconds = std::min(voxel.ageSeconds, voxel.flightDurationSeconds);
    voxel.worldPositionMeters =
        voxel.launchWorldPositionMeters + voxel.launchVelocityWorldMetersPerSecond * clampedFlightSeconds +
        0.5 * voxel.gravityAccelerationWorldMetersPerSecondSquared * (clampedFlightSeconds * clampedFlightSeconds);
    voxel.worldVelocityMetersPerSecond = voxel.launchVelocityWorldMetersPerSecond +
                                         voxel.gravityAccelerationWorldMetersPerSecondSquared * clampedFlightSeconds;
    voxel.temperatureKelvin = static_cast<float>(evaluateRadiativelyCooledTemperatureKelvin(
        static_cast<double>(voxel.initialTemperatureKelvin), static_cast<double>(voxel.ambientTemperatureKelvin),
        voxel.radiativeCoolingRateCoefficient, clampedFlightSeconds));
    if (voxel.secondaryInitialTemperatureKelvin > 0.0f) {
        voxel.secondaryTemperatureKelvin = static_cast<float>(
            evaluateRadiativelyCooledTemperatureKelvin(static_cast<double>(voxel.secondaryInitialTemperatureKelvin),
                                                       static_cast<double>(voxel.ambientTemperatureKelvin),
                                                       voxel.radiativeCoolingRateCoefficient, clampedFlightSeconds));
    }
    return voxel.ageSeconds >= voxel.flightDurationSeconds ? BallisticVoxelFlightPhase::Landed
                                                           : BallisticVoxelFlightPhase::InFlight;
}

// Builds a conserved mass, volume, enthalpy, and velocity packet for a ballistic voxel entering mobile liquid.
[[nodiscard]] inline LandedLiquidVoxelPacket buildLandedLiquidVoxelPacket(const ActiveBallisticVoxel& voxel,
                                                                          std::size_t voxelIndex,
                                                                          double physicalVolumeCubicMeters,
                                                                          bool evaluateVelocityAtFlightEnd) noexcept {
    const double targetWorldLength = glm::length(voxel.targetWorldPositionMeters);
    const glm::dvec3 fallbackChartUp =
        glm::length(voxel.chartUpUnit) > 1.0e-6 ? glm::normalize(voxel.chartUpUnit) : glm::dvec3{0.0, 1.0, 0.0};
    const glm::dvec3 landingDirectionUnit = (std::isfinite(targetWorldLength) && targetWorldLength > 1.0e-6)
                                                ? (voxel.targetWorldPositionMeters / targetWorldLength)
                                                : fallbackChartUp;
    const glm::dvec3 impactVelocityWorldMetersPerSecond =
        evaluateVelocityAtFlightEnd
            ? (voxel.launchVelocityWorldMetersPerSecond +
               voxel.gravityAccelerationWorldMetersPerSecondSquared * std::max(voxel.flightDurationSeconds, 0.0))
            : voxel.worldVelocityMetersPerSecond;
    const double densityKilogramsPerCubicMeter =
        std::max(static_cast<double>(voxel.densityKilogramsPerCubicMeter), 500.0);
    const double specificHeatJoulesPerKilogramKelvin =
        std::max(static_cast<double>(voxel.specificHeatJoulesPerKilogramKelvin), 100.0);
    return LandedLiquidVoxelPacket{
        .ejectaVoxelIndex = voxelIndex,
        .landingDirectionUnit = landingDirectionUnit,
        .impactVelocityWorldMetersPerSecond = impactVelocityWorldMetersPerSecond,
        .volumeCubicMeters = physicalVolumeCubicMeters,
        .massKilograms = physicalVolumeCubicMeters * densityKilogramsPerCubicMeter,
        .temperatureKelvin = static_cast<double>(voxel.temperatureKelvin),
        .specificHeatJoulesPerKilogramKelvin = specificHeatJoulesPerKilogramKelvin,
        .densityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter,
        .impactSpeedMetersPerSecond = glm::length(impactVelocityWorldMetersPerSecond),
    };
}

} // namespace derivean::engine::ballisticVoxels
