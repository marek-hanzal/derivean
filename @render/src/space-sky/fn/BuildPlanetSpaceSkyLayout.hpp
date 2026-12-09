#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"

namespace derivean::simulation::astronomy { struct PlanetSkyAstronomyState; struct LunarObservation; }

namespace derivean::render::world {

[[nodiscard]] SpaceSkyLayout buildPlanetSpaceSkyLayout(
    const ::derivean::simulation::astronomy::PlanetSkyAstronomyState& sky,
    const ::derivean::simulation::astronomy::LunarObservation& moon
) noexcept;

} // namespace derivean::render::world
