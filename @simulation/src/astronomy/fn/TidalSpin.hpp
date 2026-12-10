#pragma once

#include "astronomy/type/DoubleDoubleValue.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"

namespace derivean::simulation::astronomy {

struct LunarTidalTrajectory;

void evaluateTidalSpinAndPhase(const PlanetaryOrbitConfiguration& configuration,
                               const DoubleDoubleValue& startAgeSeconds, const DoubleDoubleValue& signedDurationSeconds,
                               double& earthMoonDistanceMeters, double& spinAngularVelocityRadiansPerSecond,
                               DoubleDoubleValue& integratedSpinAngleRadians,
                               LunarTidalTrajectory* lunarTrajectory = nullptr) noexcept;

} // namespace derivean::simulation::astronomy
