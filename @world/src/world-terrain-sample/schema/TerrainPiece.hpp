#pragma once

#include "world-contact/schema/ContactWindow.hpp"
#include "world-volume/schema/VolumeAddress.hpp"

namespace derivean::world {

// Convex part of the metric probe with its actual inventory owner.
struct TerrainPiece {
    VolumeAddress owner;
    ContactWindow window;
};

} // namespace derivean::world
