#pragma once

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidHelpers.hpp"
#include "mesoscale-incision/schema/MesoscaleTileSolverWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::mesoscaleIncision::detail {

inline void finalizeLinearLevelDiagonals(SubsurfaceLinearMultigridLevel& level) {
    const std::uint32_t gridSide = level.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    level.diagonalDerivative.assign(nodeCount, 0.0);
    level.inverseDiagonalDerivative.assign(nodeCount, 0.0);
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            double diagonal = level.dirichletConductance[nodeIndex];
            if (rowIndex > 0U) {
                diagonal += level.northOutflowDerivative[nodeIndex - gridSide];
            }
            if (rowIndex + 1U < gridSide) {
                diagonal += level.southOutflowDerivative[nodeIndex];
            }
            if (columnIndex > 0U) {
                diagonal += level.westOutflowDerivative[nodeIndex - 1U];
            }
            if (columnIndex + 1U < gridSide) {
                diagonal += level.eastOutflowDerivative[nodeIndex];
            }
            level.diagonalDerivative[nodeIndex] = diagonal;
            level.inverseDiagonalDerivative[nodeIndex] = diagonal > 0.0 ? (1.0 / diagonal) : 0.0;
        }
    }
}

inline void updateLinearMultigridNode(SubsurfaceLinearMultigridLevel& level, std::uint32_t rowIndex,
                                      std::uint32_t columnIndex, std::uint32_t gridSide) noexcept {
    const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
    const double inverseDiagonal = level.inverseDiagonalDerivative[nodeIndex];
    if (level.activeFreeMask[nodeIndex] == 0U || !(inverseDiagonal > 0.0)) {
        return;
    }
    double rightHandSide = level.residualCubicMetersPerSecond[nodeIndex];
    if (rowIndex > 0U) {
        rightHandSide +=
            level.southOutflowDerivative[nodeIndex - gridSide] * level.errorCorrectionMeters[nodeIndex - gridSide];
    }
    if (rowIndex + 1U < gridSide) {
        rightHandSide += level.northOutflowDerivative[nodeIndex] * level.errorCorrectionMeters[nodeIndex + gridSide];
    }
    if (columnIndex > 0U) {
        rightHandSide += level.eastOutflowDerivative[nodeIndex - 1U] * level.errorCorrectionMeters[nodeIndex - 1U];
    }
    if (columnIndex + 1U < gridSide) {
        rightHandSide += level.westOutflowDerivative[nodeIndex] * level.errorCorrectionMeters[nodeIndex + 1U];
    }
    level.errorCorrectionMeters[nodeIndex] = rightHandSide * inverseDiagonal;
}

// Symmetric Gauss-Seidel smoother: unconditionally stable on any conservative non-symmetric M-matrix Jacobian,
// sweeping both forward and backward so downwind advection along any slope direction propagates immediately.
inline void smoothLinearMultigridLevel(SubsurfaceLinearMultigridLevel& level, std::uint32_t symmetricSweeps) noexcept {
    const std::uint32_t gridSide = level.gridSide;
    for (std::uint32_t sweepIndex = 0U; sweepIndex < symmetricSweeps; ++sweepIndex) {
        for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
            for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
                updateLinearMultigridNode(level, rowIndex, columnIndex, gridSide);
            }
        }
        for (std::uint32_t rowReverse = gridSide; rowReverse > 0U; --rowReverse) {
            for (std::uint32_t columnReverse = gridSide; columnReverse > 0U; --columnReverse) {
                updateLinearMultigridNode(level, rowReverse - 1U, columnReverse - 1U, gridSide);
            }
        }
    }
}

[[nodiscard]] inline double sampleBilinearActiveCoarseScalar(std::span<const double> coarseValues,
                                                             std::span<const std::uint8_t> coarseActiveMask,
                                                             std::uint32_t coarseSide, std::uint32_t fineRow,
                                                             std::uint32_t fineColumn) noexcept {
    const double maximumCoarse = static_cast<double>(coarseSide - 1U);
    const double coordinateRow = std::clamp(0.5 * (static_cast<double>(fineRow) - 0.5), 0.0, maximumCoarse);
    const double coordinateColumn = std::clamp(0.5 * (static_cast<double>(fineColumn) - 0.5), 0.0, maximumCoarse);
    const auto rowZero = static_cast<std::uint32_t>(coordinateRow);
    const auto columnZero = static_cast<std::uint32_t>(coordinateColumn);
    const std::uint32_t rowOne = std::min(rowZero + 1U, coarseSide - 1U);
    const std::uint32_t columnOne = std::min(columnZero + 1U, coarseSide - 1U);
    const double fractionRow = coordinateRow - static_cast<double>(rowZero);
    const double fractionColumn = coordinateColumn - static_cast<double>(columnZero);

    const std::array<std::uint32_t, 4U> corners{
        rowZero * coarseSide + columnZero,
        rowZero * coarseSide + columnOne,
        rowOne * coarseSide + columnZero,
        rowOne * coarseSide + columnOne,
    };
    const std::array<double, 4U> weights{
        (1.0 - fractionRow) * (1.0 - fractionColumn),
        (1.0 - fractionRow) * fractionColumn,
        fractionRow * (1.0 - fractionColumn),
        fractionRow * fractionColumn,
    };
    double weightedSum = 0.0;
    double activeWeightSum = 0.0;
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const std::uint32_t coarseIndex = corners[cornerIndex];
        if (coarseActiveMask[coarseIndex] != 0U) {
            weightedSum += weights[cornerIndex] * coarseValues[coarseIndex];
            activeWeightSum += weights[cornerIndex];
        }
    }
    return activeWeightSum > 0.0 ? (weightedSum / activeWeightSum) : 0.0;
}

inline void buildCoarseNonlinearFluidLevel(std::uint32_t fineSide, const PorousPermeabilityField& fineField,
                                           std::span<const double> fineSurfaceMeters,
                                           std::span<const double> fineRecharge,
                                           SubsurfaceNonlinearCoarseLevel& coarseLevel) {
    const std::uint32_t coarseSide = (fineSide + 1U) / 2U;
    const std::size_t coarseCount = static_cast<std::size_t>(coarseSide) * static_cast<std::size_t>(coarseSide);
    coarseLevel.gridSide = coarseSide;
    coarseLevel.permeabilityField.gridSide = coarseSide;
    coarseLevel.permeabilityField.activePermeableMask.assign(coarseCount, 0U);
    coarseLevel.permeabilityField.sealingBaseElevationMeters.assign(coarseCount, 0.0);
    coarseLevel.permeabilityField.permeableThicknessMeters.assign(coarseCount, 0.0);
    coarseLevel.permeabilityField.effectiveHorizontalConductivityMetersPerSecond.assign(coarseCount, 0.0);
    coarseLevel.surfaceElevationMeters.assign(coarseCount, 0.0);
    coarseLevel.rechargeInputCubicMetersPerSecond.assign(coarseCount, 0.0);
    coarseLevel.hydraulicHeadMeters.assign(coarseCount, 0.0);

    for (std::uint32_t coarseRow = 0U; coarseRow < coarseSide; ++coarseRow) {
        const std::uint32_t fineRowEnd = std::min(fineSide, 2U * coarseRow + 2U);
        for (std::uint32_t coarseColumn = 0U; coarseColumn < coarseSide; ++coarseColumn) {
            const std::uint32_t fineColumnEnd = std::min(fineSide, 2U * coarseColumn + 2U);
            const std::uint32_t coarseIndex = coarseRow * coarseSide + coarseColumn;
            std::uint32_t activeCount = 0U;
            std::uint32_t totalCount = 0U;
            double allSurfaceSum = 0.0;
            double activeSurfaceSum = 0.0;
            double activeBaseSum = 0.0;
            double activeLogConductivitySum = 0.0;
            double activeRechargeSum = 0.0;
            for (std::uint32_t fineRow = 2U * coarseRow; fineRow < fineRowEnd; ++fineRow) {
                for (std::uint32_t fineColumn = 2U * coarseColumn; fineColumn < fineColumnEnd; ++fineColumn) {
                    const std::uint32_t fineIndex = fineRow * fineSide + fineColumn;
                    allSurfaceSum += fineSurfaceMeters[fineIndex];
                    ++totalCount;
                    if (fineField.activePermeableMask[fineIndex] != 0U) {
                        ++activeCount;
                        activeSurfaceSum += fineSurfaceMeters[fineIndex];
                        activeBaseSum += fineField.sealingBaseElevationMeters[fineIndex];
                        activeLogConductivitySum += std::log(
                            std::max(fineField.effectiveHorizontalConductivityMetersPerSecond[fineIndex], 1.0e-30));
                        activeRechargeSum += fineRecharge[fineIndex];
                    }
                }
            }
            if (activeCount > 0U) {
                const double inverseActive = 1.0 / static_cast<double>(activeCount);
                const double surfaceMeters = activeSurfaceSum * inverseActive;
                const double baseMeters = std::min(activeBaseSum * inverseActive, surfaceMeters);
                coarseLevel.permeabilityField.activePermeableMask[coarseIndex] = 1U;
                coarseLevel.surfaceElevationMeters[coarseIndex] = surfaceMeters;
                coarseLevel.permeabilityField.sealingBaseElevationMeters[coarseIndex] = baseMeters;
                coarseLevel.permeabilityField.permeableThicknessMeters[coarseIndex] =
                    std::max(0.0, surfaceMeters - baseMeters);
                coarseLevel.permeabilityField.effectiveHorizontalConductivityMetersPerSecond[coarseIndex] =
                    std::exp(activeLogConductivitySum * inverseActive);
                coarseLevel.rechargeInputCubicMetersPerSecond[coarseIndex] = activeRechargeSum;
            } else {
                const double surfaceMeters = totalCount > 0U ? (allSurfaceSum / static_cast<double>(totalCount)) : 0.0;
                coarseLevel.surfaceElevationMeters[coarseIndex] = surfaceMeters;
                coarseLevel.permeabilityField.sealingBaseElevationMeters[coarseIndex] = surfaceMeters;
            }
        }
    }
}

inline void prolongateCoarseSaturatedThicknessToFine(const SubsurfaceNonlinearCoarseLevel& coarseLevel,
                                                     std::uint32_t fineSide, bool useFixedHeadOuterBoundary,
                                                     const PorousPermeabilityField& fineField,
                                                     std::span<const double> fineSurfaceMeters,
                                                     std::span<double> fineHeadMeters,
                                                     std::vector<double>& scratchCoarseThickness) {
    const std::uint32_t coarseSide = coarseLevel.gridSide;
    const std::size_t coarseCount = static_cast<std::size_t>(coarseSide) * static_cast<std::size_t>(coarseSide);
    scratchCoarseThickness.resize(coarseCount);
    for (std::size_t index = 0U; index < coarseCount; ++index) {
        scratchCoarseThickness[index] =
            std::max(0.0, coarseLevel.hydraulicHeadMeters[index] -
                              coarseLevel.permeabilityField.sealingBaseElevationMeters[index]);
    }
    for (std::uint32_t fineRow = 0U; fineRow < fineSide; ++fineRow) {
        const std::uint32_t rowBase = fineRow * fineSide;
        for (std::uint32_t fineColumn = 0U; fineColumn < fineSide; ++fineColumn) {
            const std::uint32_t fineIndex = rowBase + fineColumn;
            if (fineField.activePermeableMask[fineIndex] == 0U) {
                fineHeadMeters[fineIndex] = fineSurfaceMeters[fineIndex];
                continue;
            }
            const double baseMeters = fineField.sealingBaseElevationMeters[fineIndex];
            if (useFixedHeadOuterBoundary && isGridPerimeterNode(fineRow, fineColumn, fineSide)) {
                fineHeadMeters[fineIndex] = baseMeters;
                continue;
            }
            const double interpolatedThickness = sampleBilinearActiveCoarseScalar(
                scratchCoarseThickness, coarseLevel.permeabilityField.activePermeableMask, coarseSide, fineRow,
                fineColumn);
            fineHeadMeters[fineIndex] =
                std::clamp(baseMeters + interpolatedThickness, baseMeters, fineSurfaceMeters[fineIndex]);
        }
    }
}

} // namespace derivean::engine::mesoscaleIncision::detail
