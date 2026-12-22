#pragma once

#include "double-double/schema/DoubleDouble.hpp"
#include "solar-orbit/schema/SolarOrbitElements.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] SolarOrbitElements earthSolarOrbit(doubleDouble::DoubleDoubleValue secondsFromReference) noexcept;

} // namespace derivean::simulation::astronomy
