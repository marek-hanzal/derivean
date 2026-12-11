#pragma once

#include "secular-thermal/fn/PartitionMantleDiffusionSubComponents.hpp"
#include "secular-thermal/fn/ProjectMantleSpecificFieldBounds.hpp"
#include "secular-thermal/fn/VerifyMantleDiffusionSolution.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::secularThermal {

// Commits mean-conserving column values from the converged delta-form solution `workspace.helmholtzSolution`
// (`deltaS`) on one connected component (or the whole sphere when `componentIndices` is empty).
// When `subComponentCount <= 1`, applies one exact component-wide `meanDelta` shift (annihilated by `L_C * 1 = 0`).
// When genuine multi-scale weak internal bridges split the component (`subComponentCount > 1`), evaluates exact
// antisymmetric weak-edge cut fluxes across the pre-partitioned strong sub-components, closes conservation and bound
// projection strictly per strong sub-component, and verifies per-cell conditioning, per-subcomponent written PDE
// residual, and total inventory via `verifyCommittedMantleDiffusionSolution`.
[[nodiscard]] inline bool commitMantleDiffusionSolution(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> columnMasses, std::span<const double> cellMassRatios,
    std::span<const double> inputColumnValues, std::span<double> outputColumnValues,
    MantleConvectionWorkspace& workspace, std::span<const std::uint32_t> componentIndices,
    double componentTotalMassArea, double componentMinimum, double componentMaximum, std::size_t subComponentCount,
    double activeWeakBridgeThreshold, double implicitRelativeTolerance) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const bool hasMasses = !columnMasses.empty();
    const bool useSubset = !componentIndices.empty();
    const std::size_t entryCount = useSubset ? componentIndices.size() : cellCount;
    const auto cellAt = [&](std::size_t entryIndex) noexcept -> std::size_t {
        return useSubset ? static_cast<std::size_t>(componentIndices[entryIndex]) : entryIndex;
    };

    const auto commitSubGroup = [&](std::span<const std::uint32_t> subGroupIndices, double meanDelta) noexcept -> bool {
        if (!std::isfinite(meanDelta)) {
            return false;
        }
        const bool useSubIndices = !subGroupIndices.empty();
        const std::size_t groupSize = useSubIndices ? subGroupIndices.size() : cellCount;
        bool requiresBoundProjection = false;
        for (std::size_t index = 0U; index < groupSize; ++index) {
            const std::size_t cellIndex = useSubIndices ? static_cast<std::size_t>(subGroupIndices[index]) : index;
            const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
            const double specificDelta = workspace.helmholtzSolution[cellIndex] - meanDelta;
            const double updatedColumn = inputColumnValues[cellIndex] + cellMass * specificDelta;
            const double updatedSpecific = updatedColumn / cellMass;
            if (!std::isfinite(updatedColumn) || !std::isfinite(updatedSpecific)) {
                return false;
            }
            outputColumnValues[cellIndex] = updatedColumn;
            if (updatedSpecific < componentMinimum || updatedSpecific > componentMaximum) {
                requiresBoundProjection = true;
            }
        }
        if (requiresBoundProjection) {
            projectMantleSpecificFieldOntoBounds(grid, columnMasses, componentMinimum, componentMaximum,
                                                 outputColumnValues, subGroupIndices);
            for (std::size_t index = 0U; index < groupSize; ++index) {
                const std::size_t cellIndex = useSubIndices ? static_cast<std::size_t>(subGroupIndices[index]) : index;
                if (!std::isfinite(outputColumnValues[cellIndex])) {
                    return false;
                }
            }
        }
        return true;
    };

    if (subComponentCount <= 1U) {
        double weightedDeltaSum = 0.0;
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            const std::size_t cellIndex = cellAt(entryIndex);
            const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
            weightedDeltaSum +=
                workspace.helmholtzSolution[cellIndex] * cellMass * grid.cellAreasSquareMeters[cellIndex];
        }
        if (!std::isfinite(weightedDeltaSum) ||
            !commitSubGroup(componentIndices, weightedDeltaSum / componentTotalMassArea)) {
            return false;
        }
        return verifyCommittedMantleDiffusionSolution(grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses,
                                                      cellMassRatios, inputColumnValues, outputColumnValues, workspace,
                                                      componentIndices, 1U, implicitRelativeTolerance);
    }

    for (std::size_t subComponentIndex = 0U; subComponentIndex < subComponentCount; ++subComponentIndex) {
        const std::uint32_t offsetBegin = workspace.subComponentCellOffsets[subComponentIndex];
        const std::uint32_t offsetEnd = workspace.subComponentCellOffsets[subComponentIndex + 1U];
        const std::span<const std::uint32_t> subComponentCells{workspace.subComponentBreadthFirstQueue.data() +
                                                                   offsetBegin,
                                                               static_cast<std::size_t>(offsetEnd - offsetBegin)};
        const std::uint32_t subComponentIdentifier = static_cast<std::uint32_t>(subComponentIndex + 1U);

        double subComponentMassArea = 0.0;
        double subComponentDeltaSum = 0.0;
        double cutOutflowSum = 0.0;
        for (const std::uint32_t cellIndex : subComponentCells) {
            const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
            const double capacity = cellMass * grid.cellAreasSquareMeters[cellIndex];
            subComponentMassArea += capacity;
            subComponentDeltaSum += capacity * workspace.helmholtzSolution[cellIndex];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t stencilBase = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                double edgeConductance = 0.0;
                const double edgeFourier = computeMantleDiffusionEdgeFourier(
                    grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses, workspace, edgeIndex, edgeConductance);
                if (edgeFourier <= 0.0 || edgeFourier > activeWeakBridgeThreshold) {
                    continue;
                }
                const std::uint32_t neighborIndex = workspace.cellStencilNeighbors[stencilBase + slot];
                if (workspace.subComponentIdentifiers[neighborIndex] == subComponentIdentifier) {
                    continue;
                }
                const auto& compactEdge = workspace.compactEdges[edgeIndex];
                const double firstMass = hasMasses ? columnMasses[compactEdge.firstCellIndex] : 1.0;
                const double secondMass = hasMasses ? columnMasses[compactEdge.secondCellIndex] : 1.0;
                const double firstSpecific = inputColumnValues[compactEdge.firstCellIndex] / firstMass;
                const double secondSpecific = inputColumnValues[compactEdge.secondCellIndex] / secondMass;
                const double firstDelta = workspace.helmholtzSolution[compactEdge.firstCellIndex];
                const double secondDelta = workspace.helmholtzSolution[compactEdge.secondCellIndex];
                const double firstUpdated = firstSpecific + firstDelta;
                const double secondUpdated = secondSpecific + secondDelta;
                const bool endpointOutOfBounds = firstUpdated < componentMinimum || firstUpdated > componentMaximum ||
                                                 secondUpdated < componentMinimum || secondUpdated > componentMaximum;
                const double specificDifference = endpointOutOfBounds
                                                      ? (std::clamp(firstUpdated, componentMinimum, componentMaximum) -
                                                         std::clamp(secondUpdated, componentMinimum, componentMaximum))
                                                      : ((firstSpecific - secondSpecific) + (firstDelta - secondDelta));
                const double canonicalFluxFromFirst = edgeConductance * specificDifference;
                cutOutflowSum +=
                    (cellIndex == compactEdge.firstCellIndex) ? canonicalFluxFromFirst : -canonicalFluxFromFirst;
            }
        }
        if (!std::isfinite(subComponentMassArea) || subComponentMassArea <= 0.0 || !std::isfinite(cutOutflowSum)) {
            return false;
        }
        if (subComponentCells.size() == 1U) {
            const std::size_t singleCell = subComponentCells[0U];
            const double cellMass = hasMasses ? columnMasses[singleCell] : 1.0;
            const double updatedColumn =
                inputColumnValues[singleCell] - cellMass * (cutOutflowSum / subComponentMassArea);
            const double updatedSpecific = updatedColumn / cellMass;
            if (!std::isfinite(updatedColumn) || !std::isfinite(updatedSpecific)) {
                return false;
            }
            outputColumnValues[singleCell] = std::clamp(updatedSpecific, componentMinimum, componentMaximum) * cellMass;
            continue;
        }
        const double subComponentDrift = subComponentDeltaSum + cutOutflowSum;
        if (!std::isfinite(subComponentDrift) ||
            !commitSubGroup(subComponentCells, subComponentDrift / subComponentMassArea)) {
            return false;
        }
    }
    return verifyCommittedMantleDiffusionSolution(grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses,
                                                  cellMassRatios, inputColumnValues, outputColumnValues, workspace,
                                                  componentIndices, subComponentCount, implicitRelativeTolerance);
}

} // namespace derivean::simulation::secularThermal
