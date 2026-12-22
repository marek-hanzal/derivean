#pragma once

#include "double-double/schema/DoubleDouble.hpp"
#include "tidal-orbit/schema/TidalSpinConfiguration.hpp"

namespace derivean::simulation::astronomy {

struct LunarTidalTrajectory;

struct TidalSpinInstantStateDoubleDouble {
    doubleDouble::DoubleDoubleValue earthMoonDistanceMeters;
    doubleDouble::DoubleDoubleValue spinAngularVelocityRadiansPerSecond;
};

// Evaluates instantaneous Earth-Moon distance and Earth sidereal spin angular velocity in 106-bit double-word
// precision at geological age `geologicalAgeSeconds`, respecting both the lower distance floor and the upper
// angular-momentum-conserving double-synchronous tidal lock ceiling.
[[nodiscard]] TidalSpinInstantStateDoubleDouble evaluateTidalSpinStateDoubleDouble(
    const TidalSpinConfiguration& configuration, const doubleDouble::DoubleDoubleValue& geologicalAgeSeconds) noexcept;

void evaluateTidalSpinAndPhase(const TidalSpinConfiguration& configuration,
                               const doubleDouble::DoubleDoubleValue& startAgeSeconds,
                               const doubleDouble::DoubleDoubleValue& signedDurationSeconds,
                               double& earthMoonDistanceMeters, double& spinAngularVelocityRadiansPerSecond,
                               doubleDouble::DoubleDoubleValue& integratedSpinAngleRadians,
                               LunarTidalTrajectory* lunarTrajectory = nullptr) noexcept;

} // namespace derivean::simulation::astronomy
