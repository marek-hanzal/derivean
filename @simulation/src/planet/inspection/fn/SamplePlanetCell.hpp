#pragma once

#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetCellSample.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

PlanetCellSample samplePlanetCellByIndex(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    std::uint32_t cellIndex
) noexcept;

PlanetCellSample samplePlanetAtDirection(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection
) noexcept;

} // namespace derivean::simulation::planet
