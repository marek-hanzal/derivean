#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"

namespace derivean::simulation::astronomy { struct PlanetaryAstronomyState; }

namespace derivean::render::world {

[[nodiscard]] SpaceSkyLayout buildPlanetSpaceSkyLayout(
    const ::derivean::simulation::astronomy::PlanetaryAstronomyState& astronomy
) noexcept;

} // namespace derivean::render::world
