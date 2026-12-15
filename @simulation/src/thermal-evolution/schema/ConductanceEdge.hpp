#pragma once

#include <cstdint>

namespace derivean::simulation::thermalEvolution {

// Undirected pairwise thermal conductance link between two cells (firstCellIndex < secondCellIndex).
struct ConductanceEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double conductanceWattsPerKelvin = 0.0;
};

} // namespace derivean::simulation::thermalEvolution
