#pragma once

#include "material-slice/schema/VolumeReading.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <span>

namespace derivean::render::world {

[[nodiscard]] bool buildMantleLayers(PlanetSurfaceMap& slice, const ::derivean::world::WorldGrid& grid,
                                     const simulation::planet::MantleFlow& flow,
                                     std::span<const engine::VolumeReading> readings);

} // namespace derivean::render::world
