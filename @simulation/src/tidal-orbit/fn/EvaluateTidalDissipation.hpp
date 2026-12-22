#pragma once

#include "tidal-orbit/schema/TidalSpinConfiguration.hpp"

#include <concepts>
#include <type_traits>

namespace derivean::simulation::astronomy {

struct TidalDissipationResult {
    double dissipatedEnergyJoules = 0.0;
    double meanDissipationPowerWatts = 0.0;
    double rotationalKineticEnergyLossJoules = 0.0;
    double orbitalMechanicalEnergyGainJoules = 0.0;
    double startEarthMoonDistanceMeters = 0.0;
    double endEarthMoonDistanceMeters = 0.0;
    double startSpinAngularVelocityRadiansPerSecond = 0.0;
    double endSpinAngularVelocityRadiansPerSecond = 0.0;
};

// Computes exact Earth-Moon tidal mechanical energy dissipation over [startGeologicalAgeSeconds,
// startGeologicalAgeSeconds + durationSeconds] from the exact spin-orbit mechanical energy loss:
//   Q_tidal = 0.5 * I_earth * (Omega_1^2 - Omega_2^2) - (G * M_earth * M_moon / 2) * (1/a_1 - 1/a_2) >= 0.
// Evaluated in 106-bit double-word arithmetic so substeps sum identically to the full interval even at 1 s / 4.5 Gyr
// (Peale & Cassen 1978; Zahnle et al. 2015; see docs/credits.md).
[[nodiscard]] TidalDissipationResult evaluateTidalDissipation(const TidalSpinConfiguration& configuration,
                                                              double startGeologicalAgeSeconds,
                                                              double durationSeconds) noexcept;

// Constrained adapter permitting callers with PlanetaryOrbitConfiguration (or compatible tidal spin configurations)
// to invoke evaluateTidalDissipation without coupling tidal-orbit back to astronomy.
template <typename ConfigurationType>
    requires requires(const ConfigurationType& configuration) {
        { configuration.enableTidalSpinEvolution } -> std::convertible_to<bool>;
        { configuration.earthMassKilograms } -> std::convertible_to<double>;
        { configuration.moonMassKilograms } -> std::convertible_to<double>;
        { configuration.earthMomentOfInertiaKilogramMetersSquared } -> std::convertible_to<double>;
        { configuration.initialEarthMoonDistanceMeters } -> std::convertible_to<double>;
        { configuration.presentEarthMoonDistanceMeters } -> std::convertible_to<double>;
        { configuration.tidalCalibrationHorizonSeconds } -> std::convertible_to<double>;
        { configuration.presentSiderealAngularVelocityRadiansPerSecond } -> std::convertible_to<double>;
    } && (!std::same_as<std::remove_cvref_t<ConfigurationType>, TidalSpinConfiguration>)
[[nodiscard]] inline TidalDissipationResult evaluateTidalDissipation(const ConfigurationType& configuration,
                                                                     double startGeologicalAgeSeconds,
                                                                     double durationSeconds) noexcept {
    return evaluateTidalDissipation(
        TidalSpinConfiguration{
            .enableTidalSpinEvolution = configuration.enableTidalSpinEvolution,
            .earthMassKilograms = configuration.earthMassKilograms,
            .moonMassKilograms = configuration.moonMassKilograms,
            .earthMomentOfInertiaKilogramMetersSquared = configuration.earthMomentOfInertiaKilogramMetersSquared,
            .initialEarthMoonDistanceMeters = configuration.initialEarthMoonDistanceMeters,
            .presentEarthMoonDistanceMeters = configuration.presentEarthMoonDistanceMeters,
            .tidalCalibrationHorizonSeconds = configuration.tidalCalibrationHorizonSeconds,
            .presentSiderealAngularVelocityRadiansPerSecond =
                configuration.presentSiderealAngularVelocityRadiansPerSecond,
        },
        startGeologicalAgeSeconds, durationSeconds);
}

} // namespace derivean::simulation::astronomy
