#pragma once

#include "globe-tiles/schema/GlobeTileKey.hpp"

namespace derivean::render::world {

// Visible quadtree tile prioritized coarse-to-fine and center-outward for background baking and LRU retention.
struct SelectedGlobeTile {
    GlobeTileKey key{};
    float priorityScore = 0.0f;
};

} // namespace derivean::render::world
