#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"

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
[[nodiscard]] TidalDissipationResult evaluateTidalDissipation(const PlanetaryOrbitConfiguration& configuration,
                                                              double startGeologicalAgeSeconds,
                                                              double durationSeconds) noexcept;

} // namespace derivean::simulation::astronomy
