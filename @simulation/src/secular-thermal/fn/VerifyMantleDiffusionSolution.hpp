#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::secularThermal {

// Exact capacity-weighted spanning-tree Poincare lower bound on algebraic connectivity:
//   lambda_2(C^(-1/2) L C^(-1/2)) >= 4 * G_min / ((|C| - 1) * C_tot)
// valid for every connected graph topology and every positive capacity distribution C_i > 0.
// Pointwise (l_infinity) equilibrium-collapse error satisfies
//   ||s' - s_mean||_inf <= sqrt(C_tot / C_min) / (1 + lambda_2) * ||s^n - s_mean||_inf,
// so requiring G_min > 0.25e11 * (|C| - 1) * C_tot * sqrt(C_tot / C_min) guarantees < 1e-11 pointwise error
// without ever falsely collapsing variable-mass bottlenecks.
[[nodiscard]] inline bool satisfiesAsymptoticEquilibriumCollapseBound(std::size_t componentCellCount,
                                                                      double componentMinimumEdgeConductance,
                                                                      double componentTotalMassArea,
                                                                      double componentMinimumCapacity) noexcept {
    if (componentCellCount < 2U || !std::isfinite(componentMinimumEdgeConductance) ||
        componentMinimumEdgeConductance <= 0.0 || !std::isfinite(componentTotalMassArea) ||
        componentTotalMassArea <= 0.0 || !std::isfinite(componentMinimumCapacity) || componentMinimumCapacity <= 0.0) {
        return false;
    }
    const double capacityImbalanceFactor = std::sqrt(componentTotalMassArea / componentMinimumCapacity);
    const double requiredMinimumEdgeConductance =
        0.25e11 * static_cast<double>(componentCellCount - 1U) * componentTotalMassArea * capacityImbalanceFactor;
    return std::isfinite(requiredMinimumEdgeConductance) &&
           componentMinimumEdgeConductance > requiredMinimumEdgeConductance;
}

// Verifies three post-commit invariants on `outputColumnValues` AFTER mean-drift closure and bound projection:
// 1. Exact total component mass/enthalpy conservation (`<= 1e-11` relative to pre-step absolute inventory);
// 2. Per-cell diagonal conditioning (`sum_j G_ij <= 1e10 * C_i`) rejecting non-collapsed FP64 mixed-stiffness precision
//    loss (e.g. `Fo_stiff >= 1e12` adjacent to moderate edges) before it can commit silently;
// 3. Per-strong-subcomponent written-field backward-Euler PDE L2 residual bounded by
//    `max(verifiedTolerance * ||cellEquationScale||_2, ||cellQuantizationFloor||_2)`:
//    - `verifiedTolerance = max(1e6 * tol, 1e-5)` gives 1e6 headroom over the 1e-11 PCG tolerance for post-solve
//      mean-shift/bound-projection while rejecting any > 1e-5 relative PDE discrepancy;
//    - `cellQuantizationFloor = 64 * eps * (C_i * (|s'| + |s^n|) + sum_j G_ij * (|s'_i| + |s'_j|))` (Higham 2002,
//      Theorem 3.1 & Ch. 7: ~16-20 FP64 rounding steps for 6-neighbor fluxes + column-mass round-trip `fl(m*s')/m`
//      with ~3x safety margin) prevents false rejection on realistic non-zero baselines (e.g. isothermal 1,600 K
//      variable-mass mantle at high Fo) while preventing remote contrasts across weak bridges from masking local
//      errors.
[[nodiscard]] inline bool verifyCommittedMantleDiffusionSolution(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> columnMasses, std::span<const double> cellMassRatios,
    std::span<const double> inputColumnValues, std::span<const double> outputColumnValues,
    const MantleConvectionWorkspace& workspace, std::span<const std::uint32_t> componentIndices,
    std::size_t subComponentCount, double implicitRelativeTolerance) noexcept {
    constexpr double maximumConditionedLocalFourier = 1.0e10;
    const std::size_t cellCount = grid.totalCellCount;
    const bool hasMasses = !columnMasses.empty();
    const double verifiedTolerance = std::max(1.0e6 * implicitRelativeTolerance, 1.0e-5);
    const double quantizationFactor = 64.0 * std::numeric_limits<double>::epsilon();

    double preInventory = 0.0;
    double postInventory = 0.0;
    double preAbsoluteInventory = 0.0;

    const auto verifyCellGroup = [&](std::span<const std::uint32_t> groupCells) noexcept -> bool {
        const bool useIndices = !groupCells.empty();
        const std::size_t groupSize = useIndices ? groupCells.size() : cellCount;
        double groupResidualNormSquared = 0.0;
        double groupEquationScaleNormSquared = 0.0;
        double groupQuantizationFloorNormSquared = 0.0;
        double maximumResidual = 0.0;
        double maximumEquationScale = 0.0;
        double maximumQuantizationFloor = 0.0;

        for (std::size_t index = 0U; index < groupSize; ++index) {
            const std::size_t cellIndex = useIndices ? static_cast<std::size_t>(groupCells[index]) : index;
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
            const double ratio = hasMasses ? cellMassRatios[cellIndex] : 1.0;
            const double normalizedCapacity = area * ratio;
            const double inputColumn = inputColumnValues[cellIndex];
            const double outputColumn = outputColumnValues[cellIndex];
            const double inputSpecific = inputColumn / cellMass;
            const double outputSpecific = outputColumn / cellMass;
            preInventory += area * inputColumn;
            postInventory += area * outputColumn;
            preAbsoluteInventory += area * std::abs(inputColumn);

            double cellConductanceSum = 0.0;
            double fluxDivergence = 0.0;
            double fluxMagnitudeSum = 0.0;
            double quantizationFluxScale = 0.0;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t stencilBase = cellIndex * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const double edgeLengthSquared = edgeDiffusionLengthSquaredMetersSquared[edgeIndex];
                if (edgeLengthSquared <= 0.0) {
                    continue;
                }
                const std::uint32_t neighborIndex = workspace.cellStencilNeighbors[stencilBase + slot];
                const double neighborMass = hasMasses ? columnMasses[neighborIndex] : 1.0;
                const double neighborRatio = hasMasses ? cellMassRatios[neighborIndex] : 1.0;
                const double neighborOutputSpecific = outputColumnValues[neighborIndex] / neighborMass;
                const double edgeConductance = edgeLengthSquared * 0.5 * (ratio + neighborRatio) *
                                               workspace.compactEdges[edgeIndex].edgeGeometryRatio;
                cellConductanceSum += edgeConductance;
                const double difference = outputSpecific - neighborOutputSpecific;
                fluxDivergence += edgeConductance * difference;
                fluxMagnitudeSum += edgeConductance * std::abs(difference);
                quantizationFluxScale +=
                    edgeConductance * (std::abs(outputSpecific) + std::abs(neighborOutputSpecific));
            }
            if (!std::isfinite(cellConductanceSum) ||
                cellConductanceSum > maximumConditionedLocalFourier * normalizedCapacity) {
                return false;
            }
            const double accumulationTerm = normalizedCapacity * (outputSpecific - inputSpecific);
            const double cellResidual = accumulationTerm + fluxDivergence;
            const double cellEquationScale = std::abs(accumulationTerm) + fluxMagnitudeSum;
            const double cellQuantizationFloor =
                quantizationFactor *
                (normalizedCapacity * (std::abs(outputSpecific) + std::abs(inputSpecific)) + quantizationFluxScale);
            if (!std::isfinite(cellResidual) || !std::isfinite(cellEquationScale) ||
                !std::isfinite(cellQuantizationFloor)) {
                return false;
            }
            groupResidualNormSquared += cellResidual * cellResidual;
            groupEquationScaleNormSquared += cellEquationScale * cellEquationScale;
            groupQuantizationFloorNormSquared += cellQuantizationFloor * cellQuantizationFloor;
            maximumResidual = std::max(maximumResidual, std::abs(cellResidual));
            maximumEquationScale = std::max(maximumEquationScale, cellEquationScale);
            maximumQuantizationFloor = std::max(maximumQuantizationFloor, cellQuantizationFloor);
        }
        if (!std::isfinite(groupResidualNormSquared) || !std::isfinite(groupEquationScaleNormSquared) ||
            !std::isfinite(groupQuantizationFloorNormSquared)) {
            return false;
        }
        // Guard against underflow of direct squaring on ultra-tiny sub-components (< 1e-100): if direct squaring
        // underflowed, fall back to l_infinity bound (||r||_2 / sqrt(N) <= ||r||_inf <= ||r||_2).
        const double groupResidualNorm = (groupResidualNormSquared > 0.0 || maximumResidual <= 0.0)
                                             ? std::sqrt(groupResidualNormSquared)
                                             : maximumResidual;
        const double groupEquationScaleNorm = (groupEquationScaleNormSquared > 0.0 || maximumEquationScale <= 0.0)
                                                  ? std::sqrt(groupEquationScaleNormSquared)
                                                  : maximumEquationScale;
        const double groupQuantizationFloorNorm =
            (groupQuantizationFloorNormSquared > 0.0 || maximumQuantizationFloor <= 0.0)
                ? std::sqrt(groupQuantizationFloorNormSquared)
                : maximumQuantizationFloor;
        const double allowedResidual = std::max(verifiedTolerance * groupEquationScaleNorm, groupQuantizationFloorNorm);
        return groupResidualNorm <= allowedResidual;
    };

    if (subComponentCount <= 1U) {
        if (!verifyCellGroup(componentIndices)) {
            return false;
        }
    } else {
        for (std::size_t subComponentIndex = 0U; subComponentIndex < subComponentCount; ++subComponentIndex) {
            const std::uint32_t offsetBegin = workspace.subComponentCellOffsets[subComponentIndex];
            const std::uint32_t offsetEnd = workspace.subComponentCellOffsets[subComponentIndex + 1U];
            const std::span<const std::uint32_t> subComponentCells{workspace.subComponentBreadthFirstQueue.data() +
                                                                       offsetBegin,
                                                                   static_cast<std::size_t>(offsetEnd - offsetBegin)};
            if (!verifyCellGroup(subComponentCells)) {
                return false;
            }
        }
    }
    if (!std::isfinite(preInventory) || !std::isfinite(postInventory) || !std::isfinite(preAbsoluteInventory)) {
        return false;
    }
    return std::abs(postInventory - preInventory) <= 1.0e-11 * std::max(preAbsoluteInventory, 1.0);
}

} // namespace derivean::simulation::secularThermal
