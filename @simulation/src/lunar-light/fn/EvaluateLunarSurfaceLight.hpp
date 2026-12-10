#pragma once

#include "lunar-light/schema/LunarSurfaceLight.hpp"

namespace derivean::simulation::astronomy {

struct PlanetSkyAstronomyState;

// Direct radiometric moonlight in vacuum from one confirmed sky snapshot.
// Both irradiances account for the spherical horizon. The facing-Moon plane
// is perpendicular to the disk center; the surface plane uses the given normal.
[[nodiscard]] LunarSurfaceLight evaluateLunarSurfaceLight(const PlanetSkyAstronomyState& sky,
                                                          const math::Vector3Double& surfacePositionMeters,
                                                          const math::Vector3Double& surfaceNormal,
                                                          double planetRadiusMeters) noexcept;

} // namespace derivean::simulation::astronomy
