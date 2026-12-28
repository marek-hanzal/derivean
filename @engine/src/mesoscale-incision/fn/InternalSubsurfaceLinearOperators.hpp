#pragma once

#include "mesoscale-incision/fn/InternalSubsurfaceMultigrid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::mesoscaleIncision::detail {

inline void resetLinearMultigridLevel(SubsurfaceLinearMultigridLevel& level, std::uint32_t gridSide) {
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    level.gridSide = gridSide;
    level.eastOutflowDerivative.assign(nodeCount, 0.0);
    level.westOutflowDerivative.assign(nodeCount, 0.0);
    level.southOutflowDerivative.assign(nodeCount, 0.0);
    level.northOutflowDerivative.assign(nodeCount, 0.0);
    level.dirichletConductance.assign(nodeCount, 0.0);
    level.residualCubicMetersPerSecond.assign(nodeCount, 0.0);
    level.errorCorrectionMeters.assign(nodeCount, 0.0);
    level.activeFreeMask.assign(nodeCount, 0U);
}

inline void accumulateGalerkinCoarseJacobianEdges(std::uint32_t fineSide, std::span<const std::uint8_t> fineFreeMask,
                                                  std::span<const double> fineEastOutflow,
                                                  std::span<const double> fineWestOutflow,
                                                  std::span<const double> fineSouthOutflow,
                                                  std::span<const double> fineNorthOutflow,
                                                  SubsurfaceLinearMultigridLevel& coarseLevel) {
    const std::uint32_t coarseSide = coarseLevel.gridSide;
    for (std::uint32_t rowIndex = 0U; rowIndex < fineSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * fineSide;
        const std::uint32_t coarseRowBase = (rowIndex / 2U) * coarseSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < fineSide; ++columnIndex) {
            const std::uint32_t fineIndex = rowBase + columnIndex;
            const bool fineFree = fineFreeMask[fineIndex] != 0U;
            const std::uint32_t coarseIndex = coarseRowBase + (columnIndex / 2U);
            if (columnIndex + 1U < fineSide) {
                const double eastOutflow = fineEastOutflow[fineIndex];
                const double westOutflow = fineWestOutflow[fineIndex];
                if (eastOutflow > 0.0 || westOutflow > 0.0) {
                    const bool eastFree = fineFreeMask[fineIndex + 1U] != 0U;
                    const std::uint32_t eastCoarseIndex = coarseRowBase + ((columnIndex + 1U) / 2U);
                    if (fineFree && eastFree) {
                        if (coarseIndex != eastCoarseIndex) {
                            const double symmetricDiffusion = std::min(eastOutflow, westOutflow);
                            coarseLevel.eastOutflowDerivative[coarseIndex] += eastOutflow - 0.5 * symmetricDiffusion;
                            coarseLevel.westOutflowDerivative[coarseIndex] += westOutflow - 0.5 * symmetricDiffusion;
                        }
                    } else if (fineFree) {
                        coarseLevel.dirichletConductance[coarseIndex] += eastOutflow;
                    } else if (eastFree) {
                        coarseLevel.dirichletConductance[eastCoarseIndex] += westOutflow;
                    }
                }
            }
            if (rowIndex + 1U < fineSide) {
                const double southOutflow = fineSouthOutflow[fineIndex];
                const double northOutflow = fineNorthOutflow[fineIndex];
                if (southOutflow > 0.0 || northOutflow > 0.0) {
                    const bool southFree = fineFreeMask[fineIndex + fineSide] != 0U;
                    const std::uint32_t southCoarseIndex = ((rowIndex + 1U) / 2U) * coarseSide + (columnIndex / 2U);
                    if (fineFree && southFree) {
                        if (coarseIndex != southCoarseIndex) {
                            const double symmetricDiffusion = std::min(southOutflow, northOutflow);
                            coarseLevel.southOutflowDerivative[coarseIndex] += southOutflow - 0.5 * symmetricDiffusion;
                            coarseLevel.northOutflowDerivative[coarseIndex] += northOutflow - 0.5 * symmetricDiffusion;
                        }
                    } else if (fineFree) {
                        coarseLevel.dirichletConductance[coarseIndex] += southOutflow;
                    } else if (southFree) {
                        coarseLevel.dirichletConductance[southCoarseIndex] += northOutflow;
                    }
                }
            }
        }
    }
    finalizeLinearLevelDiagonals(coarseLevel);
}

inline void buildCoarserLinearGalerkinOperator(const SubsurfaceLinearMultigridLevel& fineLevel,
                                               SubsurfaceLinearMultigridLevel& coarseLevel) {
    const std::uint32_t fineSide = fineLevel.gridSide;
    const std::uint32_t coarseSide = (fineSide + 1U) / 2U;
    resetLinearMultigridLevel(coarseLevel, coarseSide);
    for (std::uint32_t rowIndex = 0U; rowIndex < fineSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * fineSide;
        const std::uint32_t coarseRowBase = (rowIndex / 2U) * coarseSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < fineSide; ++columnIndex) {
            const std::uint32_t fineIndex = rowBase + columnIndex;
            if (fineLevel.activeFreeMask[fineIndex] != 0U) {
                const std::uint32_t coarseIndex = coarseRowBase + (columnIndex / 2U);
                coarseLevel.activeFreeMask[coarseIndex] = 1U;
                coarseLevel.dirichletConductance[coarseIndex] += fineLevel.dirichletConductance[fineIndex];
            }
        }
    }
    accumulateGalerkinCoarseJacobianEdges(fineSide, fineLevel.activeFreeMask, fineLevel.eastOutflowDerivative,
                                          fineLevel.westOutflowDerivative, fineLevel.southOutflowDerivative,
                                          fineLevel.northOutflowDerivative, coarseLevel);
}

inline void solveLinearMultigridHierarchyRecursive(std::vector<SubsurfaceLinearMultigridLevel>& levels,
                                                   std::size_t levelIndex) noexcept {
    SubsurfaceLinearMultigridLevel& currentLevel = levels[levelIndex];
    std::fill(currentLevel.errorCorrectionMeters.begin(), currentLevel.errorCorrectionMeters.end(), 0.0);
    if (levelIndex + 1U >= levels.size()) {
        smoothLinearMultigridLevel(currentLevel, 6U);
        return;
    }

    smoothLinearMultigridLevel(currentLevel, 1U);
    SubsurfaceLinearMultigridLevel& nextLevel = levels[levelIndex + 1U];
    std::fill(nextLevel.residualCubicMetersPerSecond.begin(), nextLevel.residualCubicMetersPerSecond.end(), 0.0);

    const std::uint32_t fineSide = currentLevel.gridSide;
    const std::uint32_t coarseSide = nextLevel.gridSide;
    for (std::uint32_t rowIndex = 0U; rowIndex < fineSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * fineSide;
        const std::uint32_t coarseRowBase = (rowIndex / 2U) * coarseSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < fineSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            if (currentLevel.activeFreeMask[nodeIndex] == 0U) {
                continue;
            }
            double operatorValue =
                currentLevel.diagonalDerivative[nodeIndex] * currentLevel.errorCorrectionMeters[nodeIndex];
            if (rowIndex > 0U) {
                operatorValue -= currentLevel.southOutflowDerivative[nodeIndex - fineSide] *
                                 currentLevel.errorCorrectionMeters[nodeIndex - fineSide];
            }
            if (rowIndex + 1U < fineSide) {
                operatorValue -= currentLevel.northOutflowDerivative[nodeIndex] *
                                 currentLevel.errorCorrectionMeters[nodeIndex + fineSide];
            }
            if (columnIndex > 0U) {
                operatorValue -= currentLevel.eastOutflowDerivative[nodeIndex - 1U] *
                                 currentLevel.errorCorrectionMeters[nodeIndex - 1U];
            }
            if (columnIndex + 1U < fineSide) {
                operatorValue -=
                    currentLevel.westOutflowDerivative[nodeIndex] * currentLevel.errorCorrectionMeters[nodeIndex + 1U];
            }
            nextLevel.residualCubicMetersPerSecond[coarseRowBase + (columnIndex / 2U)] +=
                currentLevel.residualCubicMetersPerSecond[nodeIndex] - operatorValue;
        }
    }

    solveLinearMultigridHierarchyRecursive(levels, levelIndex + 1U);
    for (std::uint32_t rowIndex = 0U; rowIndex < fineSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * fineSide;
        const std::uint32_t coarseRowBase = (rowIndex / 2U) * coarseSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < fineSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            if (currentLevel.activeFreeMask[nodeIndex] != 0U) {
                currentLevel.errorCorrectionMeters[nodeIndex] +=
                    nextLevel.errorCorrectionMeters[coarseRowBase + (columnIndex / 2U)];
            }
        }
    }
    smoothLinearMultigridLevel(currentLevel, 1U);
}

} // namespace derivean::engine::mesoscaleIncision::detail
