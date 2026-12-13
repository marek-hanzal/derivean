#pragma once

#include "world-terrain-sample/schema/TerrainPiece.hpp"

#include <cstddef>

namespace derivean::world {

// A positive-volume piece keeps its own walls even when several pieces
// project onto the same stock or occupy disconnected parts of the void.
struct TerrainFragment {
    TerrainPiece geometry;
    double volumeCubicMeters{};
    std::size_t share{};
};

} // namespace derivean::world
