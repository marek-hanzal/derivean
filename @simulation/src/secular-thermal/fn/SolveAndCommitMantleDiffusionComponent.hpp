#pragma once

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/CommitMantleDiffusionSolution.hpp"
#include "secular-thermal/fn/PartitionMantleDiffusionSubComponents.hpp"
#include "secular-thermal/fn/SolveComponentHelmholtz.hpp"
#include "secular-thermal/fn/SolveWeaklyBridgedSubComponents.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::secularThermal {

// Assembles the delta-form backward-Euler right-hand side `b_delta = -L_{r, l^2} * s^n`, partitions strong
// sub-components when genuine multi-scale weak internal bridges exist, solves `(diag(A * r) + L_{r, l^2}) * deltaS =
// b_delta` (via single underflow-safe L2 Jacobi-PCG with dynamic Higham 2002 sparse-matvec rounding floor on unbridged
// components or alternating M-matrix Block Gauss-Seidel across strong sub-components), and commits + verifies locally
// conserved column values via `commitMantleDiffusionSolution`.
[[nodiscard]] inline bool solveAndCommitMantleDiffusionComponent(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> columnMasses, std::span<const double> cellMassRatios, double implicitRelativeTolerance,
    std::span<const double> inputColumnValues, std::span<double> outputColumnValues,
    MantleConvectionWorkspace& workspace, std::span<const std::uint32_t> componentIndices, double componentMean,
    double componentTotalMassArea, double componentMinimum, double componentMaximum) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const bool hasMasses = !columnMasses.empty();
    const bool useSubset = !componentIndices.empty();
    const std::size_t entryCount = useSubset ? componentIndices.size() : cellCount;
    const auto cellAt = [&](std::size_t entryIndex) noexcept -> std::size_t {
        return useSubset ? static_cast<std::size_t>(componentIndices[entryIndex]) : entryIndex;
    };

    double deltaRightHandSideNormSquared = 0.0;
    double capacityAnomalyNormSquared = 0.0;
    double maximumAbsoluteRightHandSide = 0.0;
    double maximumAbsoluteAnomaly = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex = cellAt(entryIndex);
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double ratio = hasMasses ? cellMassRatios[cellIndex] : 1.0;
        const double cellSpecific = inputColumnValues[cellIndex] / cellMass;
        const std::size_t stencilBase = cellIndex * 6U;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        double diffusiveFluxDivergence = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const double weightedEdgeRatio = workspace.weightedStencilEdgeRatios[stencilBase + slot];
            if (weightedEdgeRatio <= 0.0) {
                continue;
            }
            const std::uint32_t neighborIndex = workspace.cellStencilNeighbors[stencilBase + slot];
            const double neighborMass = hasMasses ? columnMasses[neighborIndex] : 1.0;
            const double neighborSpecific = inputColumnValues[neighborIndex] / neighborMass;
            diffusiveFluxDivergence += weightedEdgeRatio * (cellSpecific - neighborSpecific);
        }
        const double rightHandSideValue = -diffusiveFluxDivergence;
        const double initialDelta = rightHandSideValue * workspace.weightedHelmholtzInverseDiagonal[cellIndex];
        const double weightedAnomaly = grid.cellAreasSquareMeters[cellIndex] * ratio * (cellSpecific - componentMean);
        if (!std::isfinite(rightHandSideValue) || !std::isfinite(initialDelta) || !std::isfinite(weightedAnomaly)) {
            return false;
        }
        workspace.helmholtzRightHandSide[cellIndex] = rightHandSideValue;
        workspace.helmholtzSolution[cellIndex] = initialDelta;
        workspace.helmholtzOperatorDirection[cellIndex] = weightedAnomaly;
        deltaRightHandSideNormSquared += rightHandSideValue * rightHandSideValue;
        capacityAnomalyNormSquared += weightedAnomaly * weightedAnomaly;
        maximumAbsoluteRightHandSide = std::max(maximumAbsoluteRightHandSide, std::abs(rightHandSideValue));
        maximumAbsoluteAnomaly = std::max(maximumAbsoluteAnomaly, std::abs(weightedAnomaly));
    }
    if (!std::isfinite(deltaRightHandSideNormSquared) || !std::isfinite(capacityAnomalyNormSquared)) {
        return false;
    }
    if (maximumAbsoluteRightHandSide <= 0.0 || maximumAbsoluteAnomaly <= 0.0) {
        if (!useSubset) {
            std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
        }
        return true;
    }

    // Recompute exact scaled Euclidean norms when ultra-tiny fields (< 1e-100) underflow direct squaring.
    double deltaNorm = std::sqrt(deltaRightHandSideNormSquared);
    if (deltaRightHandSideNormSquared <= 0.0 || maximumAbsoluteRightHandSide < 1.0e-100) {
        const double inverseMaximum = 1.0 / maximumAbsoluteRightHandSide;
        double scaledSum = 0.0;
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            const double scaled = workspace.helmholtzRightHandSide[cellAt(entryIndex)] * inverseMaximum;
            scaledSum += scaled * scaled;
        }
        deltaNorm = maximumAbsoluteRightHandSide * std::sqrt(scaledSum);
    }
    double capacityAnomalyNorm = std::sqrt(capacityAnomalyNormSquared);
    if (capacityAnomalyNormSquared <= 0.0 || maximumAbsoluteAnomaly < 1.0e-100) {
        const double inverseMaximum = 1.0 / maximumAbsoluteAnomaly;
        double scaledSum = 0.0;
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            const double scaled = workspace.helmholtzOperatorDirection[cellAt(entryIndex)] * inverseMaximum;
            scaledSum += scaled * scaled;
        }
        capacityAnomalyNorm = maximumAbsoluteAnomaly * std::sqrt(scaledSum);
    }

    std::size_t subComponentCount = 1U;
    double activeWeakBridgeThreshold = 0.0;
    if (!partitionMantleDiffusionStrongSubComponents(grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses,
                                                     cellMassRatios, inputColumnValues, workspace, componentIndices,
                                                     subComponentCount, activeWeakBridgeThreshold)) {
        return false;
    }

    bool solved = false;
    if (subComponentCount <= 1U) {
        const double minimumReferenceNorm = std::min(deltaNorm, capacityAnomalyNorm);
        const double targetResidual = std::max(implicitRelativeTolerance * minimumReferenceNorm,
                                               32.0 * std::numeric_limits<double>::epsilon() * deltaNorm);
        solved = solveComponentScreenedHelmholtz(workspace, cellCount, componentIndices,
                                                 mantleImplicitDiffusionMaximumIterations, targetResidual);
    } else {
        solved = solveWeaklyBridgedMantleSubComponents(workspace, cellCount, columnMasses, inputColumnValues,
                                                       componentIndices, subComponentCount, implicitRelativeTolerance);
    }
    if (!solved || !commitMantleDiffusionSolution(
                       grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses, cellMassRatios, inputColumnValues,
                       outputColumnValues, workspace, componentIndices, componentTotalMassArea, componentMinimum,
                       componentMaximum, subComponentCount, activeWeakBridgeThreshold, implicitRelativeTolerance)) {
        return false;
    }
    if (useSubset) {
        for (const std::uint32_t cellIndex : componentIndices) {
            workspace.helmholtzSolution[cellIndex] = 0.0;
        }
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
