#pragma once

#include "material-slice/schema/VolumeReading.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <span>

namespace derivean::render::world {

void buildMaterialLayers(PlanetSurfaceMap& slice, std::span<const engine::VolumeReading> readings);

} // namespace derivean::render::world
