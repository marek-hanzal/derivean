#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "math/schema/Vector3Double.hpp"
#include "solar-eclipse/schema/LocalSolarEclipseEvent.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Searches forward from startClock for the next solar eclipse visible above the spherical horizon at
// siteDirectionUnit * planetRadiusMeters (within maximumSearchSeconds). When requireCentralEclipse is true,
// restricts results to Total or Annular eclipses and also brackets 2nd and 3rd contact timestamps.
[[nodiscard]] LocalSolarEclipseEvent findNextLocalSolarEclipse(const PlanetaryOrbitConfiguration& configuration,
                                                               const time::SimulationClock& startClock,
                                                               const math::Vector3Double& siteDirectionUnit,
                                                               double planetRadiusMeters, double maximumSearchSeconds,
                                                               bool requireCentralEclipse = false) noexcept;

} // namespace derivean::simulation::astronomy
