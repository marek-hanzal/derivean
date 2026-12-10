#pragma once

#include "lunar-orbit/schema/LunarOrbitState.hpp"

namespace derivean::simulation::astronomy {

struct LunarTidalTrajectory;

[[nodiscard]] LunarOrbitState evaluateLunarOrbit(const LunarTidalTrajectory& trajectory, double semimajorAxisMeters,
                                                 double axialObliquityRadians, double earthSpinPhaseRadians) noexcept;

} // namespace derivean::simulation::astronomy
