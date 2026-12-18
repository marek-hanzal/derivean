#pragma once

#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Reusable generation-stamped BFS and quadrature scratch workspace shared across all bolides and baked craters in one
// step, eliminating per-impact O(cellCount) heap allocations and zero-fill sweeps.
struct ImpactFootprintScratch {
    std::vector<std::uint32_t> visitedGenerationByCell;
    std::uint32_t currentGeneration = 0U;
    std::vector<std::uint32_t> footprintCells;
    std::vector<double> accretionWeights;
    std::vector<double> meltWeights;
    std::vector<double> thermalWeights;

    [[nodiscard]] std::uint32_t beginVisitedGeneration(std::uint32_t cellCount) {
        if (visitedGenerationByCell.size() != cellCount) {
            visitedGenerationByCell.assign(cellCount, 0U);
            currentGeneration = 1U;
            return currentGeneration;
        }
        if (currentGeneration == std::numeric_limits<std::uint32_t>::max()) {
            visitedGenerationByCell.assign(cellCount, 0U);
            currentGeneration = 1U;
            return currentGeneration;
        }
        ++currentGeneration;
        return currentGeneration;
    }
};

} // namespace derivean::simulation::crustalImpacts
