#pragma once

#include "interior/schema/MantleShell.hpp"
#include "magma/schema/MantleCell.hpp"
#include "magma/schema/MaterialPortion.hpp"

#include <vector>

namespace derivean::simulation::magma {

struct MantleLayer {
    interior::MantleShell shell;
    std::vector<MantleCell> cells;                 // Indexed by the shared surface grid.
    std::vector<MaterialPortion> portions;         // Disjoint ranges owned by the cells.
    std::vector<double> lateralKilogramsPerSecond; // One signed flow per edge, first cell to second.
};

} // namespace derivean::simulation::magma
