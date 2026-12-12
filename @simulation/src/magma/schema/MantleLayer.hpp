#pragma once

#include "interior/schema/MantleShell.hpp"
#include "magma/schema/MantleCell.hpp"
#include "magma/schema/MaterialPortion.hpp"

#include <vector>

namespace derivean::simulation::magma {

struct MantleLayer {
    interior::MantleShell shell;
    std::vector<MantleCell> cells;         // Indexed by the shared surface grid.
    std::vector<MaterialPortion> portions; // Disjoint ranges owned by the cells.
};

} // namespace derivean::simulation::magma
