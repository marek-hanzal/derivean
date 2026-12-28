#pragma once

#include "mesoscale-incision/fn/InternalSubsurfaceLinearOperators.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::mesoscaleIncision::detail {

// Exact conservative M-matrix Newton-Multigrid cycle: builds the exact non-symmetric Jacobian derivatives
// (d q_ij / d h_i, -d q_ij / d h_j) across every interior edge and outcrop drain, preserving exact mass conservation
// and quadratic convergence on both flat diffusive basins and steep kinematic-wave mountain slopes.
inline void runProjectedNewtonMultigridCycle(std::uint32_t gridSide, bool useFixedHeadOuterBoundary,
                                             const PorousPermeabilityField& field,
                                             std::span<const double> surfaceElevationMeters,
                                             std::span<const double> rechargeInputCubicMetersPerSecond,
                                             SubsurfaceFluidStencil& stencil, std::span<double> hydraulicHeadMeters,
                                             MesoscaleTileSolverWorkspace& workspace) {
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    const std::uint32_t firstCoarseSide = (gridSide + 1U) / 2U;
    std::size_t hierarchyDepth = 1U;
    for (std::uint32_t side = firstCoarseSide; side > 12U; side = (side + 1U) / 2U) {
        ++hierarchyDepth;
    }
    workspace.linearMultigridLevels.resize(hierarchyDepth);
    workspace.fineActiveFreeMask.assign(nodeCount, 0U);
    stencil.eastOutflowDerivative.assign(nodeCount, 0.0);
    stencil.westOutflowDerivative.assign(nodeCount, 0.0);
    stencil.southOutflowDerivative.assign(nodeCount, 0.0);
    stencil.northOutflowDerivative.assign(nodeCount, 0.0);
    SubsurfaceLinearMultigridLevel& firstCoarse = workspace.linearMultigridLevels[0U];
    resetLinearMultigridLevel(firstCoarse, firstCoarseSide);

    bool anyFreeNode = false;
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        const std::uint32_t coarseRowBase = (rowIndex / 2U) * firstCoarseSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            if (field.activePermeableMask[nodeIndex] == 0U) {
                continue;
            }
            const double headMeters = hydraulicHeadMeters[nodeIndex];
            const double baseMeters = field.sealingBaseElevationMeters[nodeIndex];
            const double thicknessMeters = std::max(0.0, headMeters - baseMeters);
            if (columnIndex + 1U < gridSide) {
                const double conductivity = stencil.eastHarmonicConductivity[nodeIndex];
                if (conductivity > 0.0) {
                    const double eastHead = hydraulicHeadMeters[nodeIndex + 1U];
                    const double eastThickness =
                        std::max(0.0, eastHead - field.sealingBaseElevationMeters[nodeIndex + 1U]);
                    if (headMeters >= eastHead) {
                        stencil.eastOutflowDerivative[nodeIndex] =
                            conductivity * (thicknessMeters + (headMeters - eastHead));
                        stencil.westOutflowDerivative[nodeIndex] = conductivity * thicknessMeters;
                    } else {
                        stencil.eastOutflowDerivative[nodeIndex] = conductivity * eastThickness;
                        stencil.westOutflowDerivative[nodeIndex] =
                            conductivity * (eastThickness + (eastHead - headMeters));
                    }
                }
            }
            if (rowIndex + 1U < gridSide) {
                const double conductivity = stencil.southHarmonicConductivity[nodeIndex];
                if (conductivity > 0.0) {
                    const double southHead = hydraulicHeadMeters[nodeIndex + gridSide];
                    const double southThickness =
                        std::max(0.0, southHead - field.sealingBaseElevationMeters[nodeIndex + gridSide]);
                    if (headMeters >= southHead) {
                        stencil.southOutflowDerivative[nodeIndex] =
                            conductivity * (thicknessMeters + (headMeters - southHead));
                        stencil.northOutflowDerivative[nodeIndex] = conductivity * thicknessMeters;
                    } else {
                        stencil.southOutflowDerivative[nodeIndex] = conductivity * southThickness;
                        stencil.northOutflowDerivative[nodeIndex] =
                            conductivity * (southThickness + (southHead - headMeters));
                    }
                }
            }
            if (useFixedHeadOuterBoundary && isGridPerimeterNode(rowIndex, columnIndex, gridSide)) {
                continue;
            }

            const double surfaceMeters = surfaceElevationMeters[nodeIndex];
            const double nodeConductivity = field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex];
            double netOutflow = 0.0;
            double outcropDerivativeSum = 0.0;
            const auto accumulateNeighbor = [&](std::uint32_t neighborIndex, double harmonicConductivity) noexcept {
                if (field.activePermeableMask[neighborIndex] != 0U) {
                    if (harmonicConductivity > 0.0) {
                        const double neighborHead = hydraulicHeadMeters[neighborIndex];
                        const double deltaHead = headMeters - neighborHead;
                        if (deltaHead > 0.0) {
                            netOutflow += harmonicConductivity * thicknessMeters * deltaHead;
                        } else if (deltaHead < 0.0) {
                            const double neighborThickness =
                                std::max(0.0, neighborHead - field.sealingBaseElevationMeters[neighborIndex]);
                            netOutflow += harmonicConductivity * neighborThickness * deltaHead;
                        }
                    }
                } else if (nodeConductivity > 0.0) {
                    const double exitHead = std::max(baseMeters, surfaceElevationMeters[neighborIndex]);
                    if (exitHead < surfaceMeters && headMeters > exitHead) {
                        const double deltaExit = headMeters - exitHead;
                        netOutflow += nodeConductivity * thicknessMeters * deltaExit;
                        outcropDerivativeSum += nodeConductivity * (thicknessMeters + deltaExit);
                    }
                }
            };
            if (rowIndex > 0U) {
                accumulateNeighbor(nodeIndex - gridSide, stencil.southHarmonicConductivity[nodeIndex - gridSide]);
            }
            if (rowIndex + 1U < gridSide) {
                accumulateNeighbor(nodeIndex + gridSide, stencil.southHarmonicConductivity[nodeIndex]);
            }
            if (columnIndex > 0U) {
                accumulateNeighbor(nodeIndex - 1U, stencil.eastHarmonicConductivity[nodeIndex - 1U]);
            }
            if (columnIndex + 1U < gridSide) {
                accumulateNeighbor(nodeIndex + 1U, stencil.eastHarmonicConductivity[nodeIndex]);
            }
            const double nodeResidual = rechargeInputCubicMetersPerSecond[nodeIndex] - netOutflow;
            if ((headMeters <= baseMeters + 1.0e-9 && nodeResidual <= 0.0) ||
                (headMeters >= surfaceMeters - 1.0e-9 && nodeResidual >= 0.0)) {
                continue;
            }
            workspace.fineActiveFreeMask[nodeIndex] = 1U;
            const std::uint32_t coarseIndex = coarseRowBase + (columnIndex / 2U);
            firstCoarse.activeFreeMask[coarseIndex] = 1U;
            firstCoarse.residualCubicMetersPerSecond[coarseIndex] += nodeResidual;
            firstCoarse.dirichletConductance[coarseIndex] += outcropDerivativeSum;
            anyFreeNode = true;
        }
    }
    if (!anyFreeNode) {
        return;
    }

    accumulateGalerkinCoarseJacobianEdges(gridSide, workspace.fineActiveFreeMask, stencil.eastOutflowDerivative,
                                          stencil.westOutflowDerivative, stencil.southOutflowDerivative,
                                          stencil.northOutflowDerivative, firstCoarse);
    for (std::size_t levelIndex = 0U; levelIndex + 1U < hierarchyDepth; ++levelIndex) {
        buildCoarserLinearGalerkinOperator(workspace.linearMultigridLevels[levelIndex],
                                           workspace.linearMultigridLevels[levelIndex + 1U]);
    }
    solveLinearMultigridHierarchyRecursive(workspace.linearMultigridLevels, 0U);

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        const std::uint32_t coarseRowBase = (rowIndex / 2U) * firstCoarseSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            if (workspace.fineActiveFreeMask[nodeIndex] != 0U) {
                const double correctionMeters = firstCoarse.errorCorrectionMeters[coarseRowBase + (columnIndex / 2U)];
                hydraulicHeadMeters[nodeIndex] =
                    std::clamp(hydraulicHeadMeters[nodeIndex] + correctionMeters,
                               field.sealingBaseElevationMeters[nodeIndex], surfaceElevationMeters[nodeIndex]);
            }
        }
    }
}

} // namespace derivean::engine::mesoscaleIncision::detail
