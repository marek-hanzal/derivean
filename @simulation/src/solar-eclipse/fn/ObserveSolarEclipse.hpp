#pragma once

#include "solar-eclipse/schema/SolarDiscOccultation.hpp"

namespace derivean::simulation::astronomy {

struct PlanetSkyAstronomyState;

// Returns the full apparent disk coverage when some occulted rays clear the spherical horizon.
[[nodiscard]] SolarDiscOccultation observeSolarEclipse(const PlanetSkyAstronomyState& sky,
                                                       const math::Vector3Double& observerPositionMeters,
                                                       double planetRadiusMeters) noexcept;

} // namespace derivean::simulation::astronomy
