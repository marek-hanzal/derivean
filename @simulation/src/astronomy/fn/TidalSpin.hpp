#pragma once

#include "astronomy/schema/DoubleDoubleValue.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "tidal-orbit/fn/EvaluateTidalSpin.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] inline TidalSpinConfiguration extractTidalSpinConfiguration(
    const PlanetaryOrbitConfiguration& configuration) noexcept {
    return TidalSpinConfiguration{
        .enableTidalSpinEvolution = configuration.enableTidalSpinEvolution,
        .earthMassKilograms = configuration.earthMassKilograms,
        .moonMassKilograms = configuration.moonMassKilograms,
        .earthMomentOfInertiaKilogramMetersSquared = configuration.earthMomentOfInertiaKilogramMetersSquared,
        .initialEarthMoonDistanceMeters = configuration.initialEarthMoonDistanceMeters,
        .presentEarthMoonDistanceMeters = configuration.presentEarthMoonDistanceMeters,
        .tidalCalibrationHorizonSeconds = configuration.tidalCalibrationHorizonSeconds,
        .presentSiderealAngularVelocityRadiansPerSecond = configuration.presentSiderealAngularVelocityRadiansPerSecond,
    };
}

[[nodiscard]] inline TidalSpinInstantStateDoubleDouble evaluateTidalSpinStateDoubleDouble(
    const PlanetaryOrbitConfiguration& configuration, const DoubleDoubleValue& geologicalAgeSeconds) noexcept {
    return evaluateTidalSpinStateDoubleDouble(extractTidalSpinConfiguration(configuration), geologicalAgeSeconds);
}

inline void evaluateTidalSpinAndPhase(const PlanetaryOrbitConfiguration& configuration,
                                      const DoubleDoubleValue& startAgeSeconds,
                                      const DoubleDoubleValue& signedDurationSeconds, double& earthMoonDistanceMeters,
                                      double& spinAngularVelocityRadiansPerSecond,
                                      DoubleDoubleValue& integratedSpinAngleRadians,
                                      LunarTidalTrajectory* lunarTrajectory = nullptr) noexcept {
    evaluateTidalSpinAndPhase(extractTidalSpinConfiguration(configuration), startAgeSeconds, signedDurationSeconds,
                              earthMoonDistanceMeters, spinAngularVelocityRadiansPerSecond, integratedSpinAngleRadians,
                              lunarTrajectory);
}

} // namespace derivean::simulation::astronomy
