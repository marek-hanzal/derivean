#pragma once

#include "lunar-eclipse/schema/LunarEclipseKind.hpp"
#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

struct PlanetSkyAstronomyState;

// Classifies intersection of the lunar sphere with Earth's geometric shadow.
[[nodiscard]] LunarEclipseKind evaluateLunarEclipse(const PlanetSkyAstronomyState& sky,
                                                    double planetRadiusMeters) noexcept;

// Direct sunlight at a point on the Moon. The caller applies incidence separately.
[[nodiscard]] double computeLunarDirectSunlightFraction(const PlanetSkyAstronomyState& sky,
                                                        const math::Vector3Double& lunarSurfacePositionMeters,
                                                        double planetRadiusMeters) noexcept;

} // namespace derivean::simulation::astronomy
