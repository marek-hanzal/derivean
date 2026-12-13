#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-terrain/schema/Terrain.hpp"

namespace derivean::world {

[[nodiscard]] bool indexRifts(Terrain& terrain, const WorldGrid& grid);

} // namespace derivean::world
