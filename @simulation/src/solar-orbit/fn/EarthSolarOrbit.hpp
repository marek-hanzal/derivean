#pragma once

#include "astronomy/schema/DoubleDoubleValue.hpp"
#include "solar-orbit/schema/SolarOrbitElements.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] SolarOrbitElements earthSolarOrbit(DoubleDoubleValue secondsFromReference) noexcept;

} // namespace derivean::simulation::astronomy
