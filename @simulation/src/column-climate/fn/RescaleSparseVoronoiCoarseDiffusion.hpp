#pragma once

#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnClimate::detail {

// Piecewise-constant 4:1 aggregation inflates 2D diffusive Laplacian energy by ~2x per coarsening step while keeping
// mass and advective edge fluxes exact (1.0x; Notay 2010 Theorem 2.1; docs/credits.md).
inline constexpr double coarseSymmetricDiffusionRescaleFactor = 0.5;

// Rescales only the symmetric diffusive component of each coarse edge pair by 0.5 while clamping at the exact upwind
// floor |skew| so mass diagonals, skew-symmetric advection/Coriolis fluxes, and M-matrix stability stay exact.
inline void rescaleCoarseLevelSymmetricDiffusion(SparseVoronoiCoarseMatrixLevel& level) noexcept {
    const std::uint32_t cellCount = level.cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (level.activeCellMask[cellIndex] == 0U) {
            continue;
        }
        const std::uint32_t rowBegin = level.rowOffsets[cellIndex];
        const std::uint32_t rowEnd = level.rowOffsets[cellIndex + 1U];
        for (std::uint32_t entry = rowBegin; entry < rowEnd; ++entry) {
            const std::uint32_t neighborIndex = level.neighborCellIndices[entry];
            if (neighborIndex <= cellIndex) {
                continue;
            }
            const auto neighborBegin = level.neighborCellIndices.begin() + level.rowOffsets[neighborIndex];
            const auto neighborEnd = level.neighborCellIndices.begin() + level.rowOffsets[neighborIndex + 1U];
            const auto reverseIterator = std::lower_bound(neighborBegin, neighborEnd, cellIndex);
            const bool hasReverse = (reverseIterator != neighborEnd && *reverseIterator == cellIndex);
            const std::uint32_t reverseEntry =
                hasReverse ? static_cast<std::uint32_t>(reverseIterator - level.neighborCellIndices.begin()) : 0U;

            const double forwardWeight = level.offDiagonalWeights[entry];
            const double reverseWeight = hasReverse ? level.offDiagonalWeights[reverseEntry] : 0.0;
            const double symmetricPart = 0.5 * (forwardWeight + reverseWeight);
            const double skewPart = 0.5 * (forwardWeight - reverseWeight);
            if (symmetricPart < 0.0) {
                const double scaledSymmetric =
                    -std::max(coarseSymmetricDiffusionRescaleFactor * (-symmetricPart), std::abs(skewPart));
                const double symmetricDelta = scaledSymmetric - symmetricPart;
                level.offDiagonalWeights[entry] = scaledSymmetric + skewPart;
                level.diagonalWeights[cellIndex] -= symmetricDelta;
                level.baseTransportDiagonalWeights[cellIndex] -= symmetricDelta;
                if (hasReverse) {
                    level.offDiagonalWeights[reverseEntry] = scaledSymmetric - skewPart;
                    level.diagonalWeights[neighborIndex] -= symmetricDelta;
                    level.baseTransportDiagonalWeights[neighborIndex] -= symmetricDelta;
                }
            }
        }
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (level.activeCellMask[cellIndex] == 0U) {
            continue;
        }
        const double diagonal = level.diagonalWeights[cellIndex];
        level.inverseDiagonalWeights[cellIndex] =
            (std::abs(diagonal) > minimumDiagonalMagnitude && std::isfinite(diagonal)) ? (1.0 / diagonal) : 0.0;
    }
}

} // namespace derivean::simulation::columnClimate::detail
