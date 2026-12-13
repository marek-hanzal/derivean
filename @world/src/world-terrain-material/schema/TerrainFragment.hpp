#pragma once

#include "world-material/schema/MaterialView.hpp"
#include "world-terrain-sample/schema/TerrainPiece.hpp"

#include <cstddef>

namespace derivean::world {

// A positive-volume piece keeps its own walls even when several pieces
// project onto the same stock or occupy disconnected parts of the void.
struct TerrainFragment {
    TerrainPiece geometry;
    double volumeCubicMeters{};
    // Keep the validated plane pinned through projection, even with a one-plane archive cache.
    MaterialView stock;
    std::size_t share{};
};

} // namespace derivean::world
