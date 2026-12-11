#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

// Sparse symmetric flexural conductance graph for the locally conservative TPFA screened Helmholtz operator
// (M + K_flex). Uses a branchless 6-tap flat stencil on SCVT duals and compressed sparse rows on general graphs.
struct CompressedFlexuralGraph {
    bool useSixTapStencil = false;
    std::vector<std::uint32_t> rowOffsets;
    std::vector<std::uint32_t> neighborCellIndices;
    std::vector<double> neighborConductancesSquareMeters;
    std::vector<double> diagonalEntriesSquareMeters;
};

} // namespace derivean::simulation::planetaryIsostasy
