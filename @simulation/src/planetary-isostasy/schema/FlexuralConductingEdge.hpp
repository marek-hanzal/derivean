#pragma once

#include <cstdint>

namespace derivean::simulation::planetaryIsostasy {

// Single validated undirected conducting edge shared identically by connected-component partitioning,
// flexural Helmholtz matrix assembly, and conservative antisymmetric edge-flux reconstruction.
struct FlexuralConductingEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double conductanceSquareMeters = 0.0;
};

} // namespace derivean::simulation::planetaryIsostasy
