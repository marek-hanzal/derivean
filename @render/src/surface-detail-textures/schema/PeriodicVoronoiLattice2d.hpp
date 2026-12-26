#pragma once

#include "surface-detail-textures/schema/PeriodicVoronoiCell.hpp"

#include <vector>

namespace derivean::render::world {

// Precomputed periodic 2D Voronoi lattice storing deterministic jittered feature cells for exact edge-distance queries.
struct PeriodicVoronoiLattice2d {
    int periodCellsX = 1;
    int periodCellsY = 1;
    std::vector<PeriodicVoronoiCell> cells;
};

} // namespace derivean::render::world
