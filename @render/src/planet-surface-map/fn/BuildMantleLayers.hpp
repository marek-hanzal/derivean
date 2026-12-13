#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

namespace derivean::render::world {

[[nodiscard]] bool buildMantleLayers(PlanetSurfaceMap& slice, const ::derivean::world::WorldGrid& grid,
                                     const simulation::planet::MantleFlow& flow, double depthMeters);

} // namespace derivean::render::world
