#pragma once

#include "astronomy/schema/DoubleDoubleValue.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"

namespace derivean::simulation::astronomy {

struct LunarTidalTrajectory;

struct TidalSpinInstantStateDoubleDouble {
    DoubleDoubleValue earthMoonDistanceMeters;
    DoubleDoubleValue spinAngularVelocityRadiansPerSecond;
};

// Evaluates instantaneous Earth-Moon distance and Earth sidereal spin angular velocity in 106-bit double-word
// precision at geological age `geologicalAgeSeconds`, respecting both the lower distance floor and the upper
// angular-momentum-conserving double-synchronous tidal lock ceiling.
[[nodiscard]] TidalSpinInstantStateDoubleDouble evaluateTidalSpinStateDoubleDouble(
    const PlanetaryOrbitConfiguration& configuration, const DoubleDoubleValue& geologicalAgeSeconds) noexcept;

void evaluateTidalSpinAndPhase(const PlanetaryOrbitConfiguration& configuration,
                               const DoubleDoubleValue& startAgeSeconds, const DoubleDoubleValue& signedDurationSeconds,
                               double& earthMoonDistanceMeters, double& spinAngularVelocityRadiansPerSecond,
                               DoubleDoubleValue& integratedSpinAngleRadians,
                               LunarTidalTrajectory* lunarTrajectory = nullptr) noexcept;

} // namespace derivean::simulation::astronomy
