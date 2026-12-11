#pragma once

#include "solar-orbit/schema/SolarOrbitElements.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] SolarOrbitElements earthSolarOrbit(double secondsFromReference) noexcept;

} // namespace derivean::simulation::astronomy
