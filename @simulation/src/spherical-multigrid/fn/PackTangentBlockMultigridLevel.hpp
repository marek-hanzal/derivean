#pragma once

#include "spherical-multigrid/schema/TangentBlockMultigridOperator.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid::detail {

inline constexpr std::uint32_t parallelBuildCellThreshold = 4096U;

[[nodiscard]] constexpr std::uint32_t computeBuildChunkSize(std::uint32_t cellCount) noexcept {
    if (cellCount >= 16384U) {
        return 1707U;
    }
    if (cellCount >= 8192U) {
        return 854U;
    }
    return 256U;
}

void packScaledFloatLevelInPlace(const TangentBlockMatrixView& matrix, std::span<const Block2x2> inverseDiagonalBlocks,
                                 double matrixScale, double inverseMatrixScale, bool copyTopology,
                                 ScaledFloatTangentBlockMatrix& packedOut, core::WorkQueue* workQueue);

[[nodiscard]] bool factorCoarsestTangentBlockLevel(const TangentBlockMultigridLevel& coarsestLevel,
                                                   std::vector<double>& lowerTriangleScratch,
                                                   DenseCholeskyFactor& factorOut);

} // namespace derivean::simulation::sphericalMultigrid::detail
