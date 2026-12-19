#pragma once

#include <cstdint>

namespace derivean::simulation::columnFracture {

struct ColumnFractureStepSummary {
    std::uint32_t newlyFracturedEdgeCount = 0U;
    std::uint32_t activeDamagedEdgeCount = 0U;
    std::uint32_t cascadePassesExecuted = 0U;
    std::uint32_t totalLinearSolverIterations = 0U;
    double maximumTensileStressPascals = 0.0;
    double maximumEdgeDamage = 0.0;
    double maximumStrainRatePerSecond = 0.0;
};

} // namespace derivean::simulation::columnFracture
