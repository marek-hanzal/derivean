#pragma once

#include "lunar-observation/schema/LunarObservation.hpp"

namespace derivean::simulation::astronomy {

struct PlanetSkyAstronomyState;

[[nodiscard]] LunarObservation observeMoon(const PlanetSkyAstronomyState& sky,
                                           const math::Vector3Double& observerPositionMeters) noexcept;

} // namespace derivean::simulation::astronomy
