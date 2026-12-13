#pragma once

#include "solar-corona/schema/SolarCoronaState.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] SolarCoronaState evaluateSolarCorona(const time::SimulationClock& confirmedClock,
                                                   double wrappedEarthSpinPhaseRadians) noexcept;

} // namespace derivean::simulation::astronomy
