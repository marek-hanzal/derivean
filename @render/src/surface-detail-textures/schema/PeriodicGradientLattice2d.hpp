#pragma once

#include <vector>

namespace derivean::render::world {

// Precomputed periodic 2D unit-gradient lattice padded by one wrapped row and column for branchless sampling.
struct PeriodicGradientLattice2d {
    int periodCellsX = 1;
    int periodCellsY = 1;
    std::vector<float> gradientComponentsX;
    std::vector<float> gradientComponentsY;
};

} // namespace derivean::render::world
