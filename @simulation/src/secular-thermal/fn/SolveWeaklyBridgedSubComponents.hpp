#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/SolveComponentHelmholtz.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::secularThermal {

// Solves the coupled delta system across strong sub-components separated by weak internal bridges
// (`edgeFourier <= min(1e-2, 1e-4 * maxFo)`) via alternating forward/backward M-matrix Block Gauss-Seidel.
// Because every cut edge satisfies `G_e <= 1e-2 * min(C_i, C_j)` and every Voronoi cell has <= 6 neighbors, each block
// operator is a strictly diagonally dominant M-matrix with guaranteed l_infinity contraction factor
// `<= 6*tau/(1+6*tau) < 0.057` per sweep.
// Key numerical safeguards:
// - Underflow-safe Euclidean norms (`maxAbs * sqrt(sum (v / maxAbs)^2)`) avoid subnormal collapse on distant blocks;
// - Field quantization floor (`(1/32) * eps * ||C_k * s^n_k||_2`, 1/32 ULP of `s^n_k`) stops unrepresentable far-field
//   tails without altering any bit of `outputColumnValues = inputColumnValues + m * deltaS`;
// - Bridge-driven reference norm `min(||b_block||, max(||C a||, ||b_cut||))` preserves precision on stiff caps while
//   never crushing uniform/near-uniform blocks driven across a stronger bridge;
// - Dynamic Higham (2002) sparse-matvec floor (`computeScreenedHelmholtzMatvecRoundingFloor`) matches inner PCG;
// - Alternating forward/backward sweeps (up to 256) propagate zero-baseline wavefronts across arbitrary spherical
// paths.
[[nodiscard]] inline bool solveWeaklyBridgedMantleSubComponents(
    MantleConvectionWorkspace& workspace, std::size_t totalCellCount, std::span<const double> columnMasses,
    std::span<const double> inputColumnValues, std::span<const std::uint32_t> componentCellIndices,
    std::size_t subComponentCount, double implicitRelativeTolerance) noexcept {
    constexpr std::uint32_t maximumBlockSweeps = 256U;
    constexpr double fieldQuantizationFraction = 0.03125 * std::numeric_limits<double>::epsilon();
    const bool hasMasses = !columnMasses.empty();
    const bool useSubset = !componentCellIndices.empty();
    const std::size_t entryCount = useSubset ? componentCellIndices.size() : totalCellCount;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex =
            useSubset ? static_cast<std::size_t>(componentCellIndices[entryIndex]) : entryIndex;
        workspace.helmholtzSolution[cellIndex] = 0.0;
    }

    const double* diagonalPointer = workspace.weightedHelmholtzDiagonal.data();
    const double* inverseDiagonalPointer = workspace.weightedHelmholtzInverseDiagonal.data();
    const std::uint32_t* neighborPointer = workspace.cellStencilNeighbors.data();
    const double* edgeRatioPointer = workspace.weightedStencilEdgeRatios.data();
    const std::uint32_t* subComponentPointer = workspace.subComponentIdentifiers.data();
    const double* deltaRightHandSidePointer = workspace.helmholtzRightHandSide.data();
    double* blockRightHandSidePointer = workspace.blockRightHandSide.data();
    double* residualScratchPointer = workspace.helmholtzResidual.data();
    double* cutScratchPointer = workspace.helmholtzOperatorDirection.data();
    double* solutionPointer = workspace.helmholtzSolution.data();

    const auto computeScaledNorm = [](std::span<const std::uint32_t> cells, const double* values,
                                      double maximumAbsolute) noexcept -> double {
        if (maximumAbsolute <= 0.0) {
            return 0.0;
        }
        const double inverseMaximum = 1.0 / maximumAbsolute;
        double scaledSumSquared = 0.0;
        for (const std::uint32_t cellIndex : cells) {
            const double scaled = values[cellIndex] * inverseMaximum;
            scaledSumSquared += scaled * scaled;
        }
        return maximumAbsolute * std::sqrt(scaledSumSquared);
    };

    for (std::uint32_t sweep = 0U; sweep < maximumBlockSweeps; ++sweep) {
        bool allBlocksConverged = true;
        const bool reverseSweep = (sweep % 2U) == 1U;
        for (std::size_t stepIndex = 0U; stepIndex < subComponentCount; ++stepIndex) {
            const std::size_t subComponentIndex = reverseSweep ? (subComponentCount - 1U - stepIndex) : stepIndex;
            const std::uint32_t offsetBegin = workspace.subComponentCellOffsets[subComponentIndex];
            const std::uint32_t offsetEnd = workspace.subComponentCellOffsets[subComponentIndex + 1U];
            const std::span<const std::uint32_t> subComponentCells{workspace.subComponentBreadthFirstQueue.data() +
                                                                       offsetBegin,
                                                                   static_cast<std::size_t>(offsetEnd - offsetBegin)};
            const std::uint32_t subComponentIdentifier = static_cast<std::uint32_t>(subComponentIndex + 1U);

            double maximumRightHandSide = 0.0;
            double maximumResidual = 0.0;
            double maximumCutForcing = 0.0;
            for (const std::uint32_t cellIndex : subComponentCells) {
                const std::size_t base = static_cast<std::size_t>(cellIndex) * 6U;
                const double cellSpecific = inputColumnValues[cellIndex] / (hasMasses ? columnMasses[cellIndex] : 1.0);
                double externalCoupling = 0.0;
                double externalInitialForcing = 0.0;
                double internalCoupling = 0.0;
                for (std::size_t slot = 0U; slot < 6U; ++slot) {
                    const double weight = edgeRatioPointer[base + slot];
                    if (weight <= 0.0) {
                        continue;
                    }
                    const std::uint32_t neighborIndex = neighborPointer[base + slot];
                    if (subComponentPointer[neighborIndex] == subComponentIdentifier) {
                        internalCoupling += weight * solutionPointer[neighborIndex];
                    } else {
                        const double neighborSpecific =
                            inputColumnValues[neighborIndex] / (hasMasses ? columnMasses[neighborIndex] : 1.0);
                        externalInitialForcing += weight * (neighborSpecific - cellSpecific);
                        externalCoupling += weight * solutionPointer[neighborIndex];
                    }
                }
                const double blockRightHandSideValue = deltaRightHandSidePointer[cellIndex] + externalCoupling;
                const double blockResidual =
                    blockRightHandSideValue -
                    (diagonalPointer[cellIndex] * solutionPointer[cellIndex] - internalCoupling);
                const double cutForcing = externalInitialForcing + externalCoupling;
                if (!std::isfinite(blockRightHandSideValue) || !std::isfinite(blockResidual) ||
                    !std::isfinite(cutForcing)) {
                    return false;
                }
                blockRightHandSidePointer[cellIndex] = blockRightHandSideValue;
                residualScratchPointer[cellIndex] = blockResidual;
                cutScratchPointer[cellIndex] = cutForcing;
                maximumRightHandSide = std::max(maximumRightHandSide, std::abs(blockRightHandSideValue));
                maximumResidual = std::max(maximumResidual, std::abs(blockResidual));
                maximumCutForcing = std::max(maximumCutForcing, std::abs(cutForcing));
            }

            if (maximumRightHandSide <= 0.0) {
                if (maximumResidual > 0.0) {
                    for (const std::uint32_t cellIndex : subComponentCells) {
                        solutionPointer[cellIndex] = 0.0;
                    }
                    allBlocksConverged = false;
                }
                continue;
            }

            const double blockRightHandSideNorm =
                computeScaledNorm(subComponentCells, blockRightHandSidePointer, maximumRightHandSide);
            const double currentResidualNorm =
                computeScaledNorm(subComponentCells, residualScratchPointer, maximumResidual);
            const double cutRightHandSideNorm =
                computeScaledNorm(subComponentCells, cutScratchPointer, maximumCutForcing);
            const double capacityAnomalyNorm =
                std::sqrt(workspace.subComponentCapacityAnomalyNormsSquared[subComponentIndex]);
            const double fieldQuantizationFloor =
                fieldQuantizationFraction *
                std::sqrt(workspace.subComponentFieldCapacityNormsSquared[subComponentIndex]);
            if (!std::isfinite(blockRightHandSideNorm) || !std::isfinite(currentResidualNorm) ||
                !std::isfinite(cutRightHandSideNorm) || !std::isfinite(fieldQuantizationFloor)) {
                return false;
            }

            const double drivingScale = std::max(capacityAnomalyNorm, cutRightHandSideNorm);
            const double referenceNorm =
                drivingScale > 0.0 ? std::min(blockRightHandSideNorm, drivingScale) : blockRightHandSideNorm;
            const double subComponentTarget = std::max(
                {implicitRelativeTolerance * referenceNorm,
                 32.0 * std::numeric_limits<double>::epsilon() * blockRightHandSideNorm, fieldQuantizationFloor});
            if (currentResidualNorm <= subComponentTarget) {
                continue;
            }
            const double matvecRoundingFloor = computeScreenedHelmholtzMatvecRoundingFloor(
                workspace, totalCellCount, subComponentCells, blockRightHandSidePointer, solutionPointer,
                subComponentIdentifier);
            if (std::isfinite(matvecRoundingFloor) && currentResidualNorm <= matvecRoundingFloor) {
                continue;
            }

            allBlocksConverged = false;
            if (subComponentCells.size() == 1U) {
                const std::uint32_t singleCell = subComponentCells[0U];
                const double exactDelta = blockRightHandSidePointer[singleCell] * inverseDiagonalPointer[singleCell];
                if (!std::isfinite(exactDelta)) {
                    return false;
                }
                solutionPointer[singleCell] = exactDelta;
                continue;
            }
            if (sweep == 0U) {
                for (const std::uint32_t cellIndex : subComponentCells) {
                    const double initialDelta =
                        blockRightHandSidePointer[cellIndex] * inverseDiagonalPointer[cellIndex];
                    if (!std::isfinite(initialDelta)) {
                        return false;
                    }
                    solutionPointer[cellIndex] = initialDelta;
                }
            }
            if (!solveComponentScreenedHelmholtz(workspace, totalCellCount, subComponentCells,
                                                 mantleImplicitDiffusionMaximumIterations, subComponentTarget,
                                                 subComponentIdentifier, blockRightHandSidePointer)) {
                return false;
            }
        }
        if (allBlocksConverged) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::simulation::secularThermal
