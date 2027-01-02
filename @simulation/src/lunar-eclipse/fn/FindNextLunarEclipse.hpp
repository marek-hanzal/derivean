#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "lunar-eclipse/schema/LocalLunarEclipseEvent.hpp"
#include "math/schema/Vector3Double.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Searches forward from startClock for the next lunar eclipse visible above the spherical horizon at
// siteDirectionUnit * planetRadiusMeters (within maximumSearchSeconds). When requireTotalEclipse is true,
// restricts results to total umbral lunar eclipses (Blood Moon) and brackets umbral entry and exit timestamps.
[[nodiscard]] LocalLunarEclipseEvent findNextLocalLunarEclipse(const PlanetaryOrbitConfiguration& configuration,
                                                               const time::SimulationClock& startClock,
                                                               const math::Vector3Double& siteDirectionUnit,
                                                               double planetRadiusMeters, double maximumSearchSeconds,
                                                               bool requireTotalEclipse = true) noexcept;

} // namespace derivean::simulation::astronomy
