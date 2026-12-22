#pragma once

#include "spherical-multigrid/schema/CompactScalarLaplacianCell.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {

struct CompactScalarLaplacianGeometry {
    std::vector<CompactScalarLaplacianCell> cells;
    // Immutable CSR topology for spherical geometric multigrid Helmholtz solves (built once per grid).
    std::vector<std::size_t> csrRowOffsets;
    std::vector<std::uint32_t> csrNeighborCells;
    std::vector<double> csrNeighborConductances;
};

} // namespace derivean::simulation::sphericalMultigrid
