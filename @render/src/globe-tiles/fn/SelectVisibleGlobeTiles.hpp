#pragma once

#include "globe-tiles/schema/GlobeTileSelectionRequest.hpp"
#include "globe-tiles/schema/SelectedGlobeTile.hpp"

#include <vector>

namespace derivean::render::world {

// Selects visible equiangular cubed-sphere quadtree tiles coarse-to-fine and center-outward for either the 3D
// perspective orbital globe or the 2:1 equirectangular flat map. Always includes all 6 level-0 root tiles.
[[nodiscard]] std::vector<SelectedGlobeTile> selectVisibleGlobeTiles(const GlobeTileSelectionRequest& selectionRequest);

} // namespace derivean::render::world
