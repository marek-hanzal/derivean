#pragma once

#include "planet-surface-astronomy/schema/SurfaceSkyObservation.hpp"

namespace derivean::simulation::astronomy {
struct PlanetSkyAstronomyState;
}

namespace derivean::application {

[[nodiscard]] SurfaceSkyObservation observeSurfaceSky(const simulation::astronomy::PlanetSkyAstronomyState& sky,
                                                      const simulation::math::Vector3Double& observerPositionMeters,
                                                      double planetRadiusMeters) noexcept;

} // namespace derivean::application
