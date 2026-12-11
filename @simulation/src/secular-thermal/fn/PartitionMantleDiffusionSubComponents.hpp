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

// Evaluates the conservative edge conductance `G_e = l_e^2 * 0.5 * (m_i + m_j) * (L_e / d_e)` and the endpoint-limited
// edge Fourier number `G_e / min(C_i, C_j)`. Dividing by `min(C_i, C_j)` guarantees that every weak bridge edge with
// `edgeFourier <= activeWeakBridgeThreshold <= 1e-2` satisfies `G_e <= 1e-2 * C` on BOTH incident endpoints, giving a
// strict M-matrix Block Gauss-Seidel contraction factor <= 6*tau / (1 + 6*tau) < 0.057 on arbitrary capacity ratios.
[[nodiscard]] inline double computeMantleDiffusionEdgeFourier(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> columnMasses, const MantleConvectionWorkspace& workspace, std::uint32_t edgeIndex,
    double& edgeConductanceOut) noexcept {
    const double edgeLengthSquared = edgeDiffusionLengthSquaredMetersSquared[edgeIndex];
    if (edgeLengthSquared <= 0.0) {
        edgeConductanceOut = 0.0;
        return 0.0;
    }
    const auto& compactEdge = workspace.compactEdges[edgeIndex];
    const bool hasMasses = !columnMasses.empty();
    const double firstMass = hasMasses ? columnMasses[compactEdge.firstCellIndex] : 1.0;
    const double secondMass = hasMasses ? columnMasses[compactEdge.secondCellIndex] : 1.0;
    edgeConductanceOut = edgeLengthSquared * 0.5 * (firstMass + secondMass) * compactEdge.edgeGeometryRatio;
    const double limitingCapacity = std::min(grid.cellAreasSquareMeters[compactEdge.firstCellIndex] * firstMass,
                                             grid.cellAreasSquareMeters[compactEdge.secondCellIndex] * secondMass);
    return edgeConductanceOut / limitingCapacity;
}

// Partitions one connected diffusion component (or the whole sphere when `componentIndices` is empty) into strong
// sub-components separated by genuine multi-scale weak internal bridges (`0 < edgeFourier <= min(1e-2, 1e-4 * maxFo)`).
// Stores contiguous strong sub-component slices in `workspace.subComponentBreadthFirstQueue` indexed by
// `workspace.subComponentCellOffsets[0..subComponentCountOut]` and 1-based labels in `subComponentIdentifiers`.
// When no genuine multi-scale bridge splits the component (`subComponentCountOut == 1`), returns immediately with zero
// sub-component solver or commit overhead.
[[nodiscard]] inline bool partitionMantleDiffusionStrongSubComponents(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> columnMasses, std::span<const double> cellMassRatios,
    std::span<const double> inputColumnValues, MantleConvectionWorkspace& workspace,
    std::span<const std::uint32_t> componentIndices, std::size_t& subComponentCountOut,
    double& activeWeakBridgeThresholdOut) noexcept {
    constexpr double weakBridgeFourierThreshold = 1.0e-2;
    const std::size_t cellCount = grid.totalCellCount;
    const bool hasMasses = !columnMasses.empty();
    const bool useSubset = !componentIndices.empty();
    const std::size_t entryCount = useSubset ? componentIndices.size() : cellCount;
    const auto cellAt = [&](std::size_t entryIndex) noexcept -> std::size_t {
        return useSubset ? static_cast<std::size_t>(componentIndices[entryIndex]) : entryIndex;
    };

    double maximumEdgeFourier = 0.0;
    double minimumPositiveEdgeFourier = std::numeric_limits<double>::infinity();
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex = cellAt(entryIndex);
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            double edgeConductance = 0.0;
            const double edgeFourier = computeMantleDiffusionEdgeFourier(
                grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses, workspace,
                grid.cellIncidentEdgeIndices[cellIndex][slot], edgeConductance);
            if (!std::isfinite(edgeFourier)) {
                return false;
            }
            if (edgeFourier > 0.0) {
                maximumEdgeFourier = std::max(maximumEdgeFourier, edgeFourier);
                minimumPositiveEdgeFourier = std::min(minimumPositiveEdgeFourier, edgeFourier);
            }
        }
    }

    const double activeWeakBridgeThreshold = std::min(weakBridgeFourierThreshold, 1.0e-4 * maximumEdgeFourier);
    activeWeakBridgeThresholdOut = activeWeakBridgeThreshold;
    if (maximumEdgeFourier <= 0.0 || minimumPositiveEdgeFourier > activeWeakBridgeThreshold) {
        subComponentCountOut = 1U;
        return true;
    }

    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        workspace.subComponentIdentifiers[cellAt(entryIndex)] = 0U;
    }

    std::size_t subComponentCount = 0U;
    std::size_t packedCount = 0U;
    workspace.subComponentCellOffsets[0U] = 0U;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t seedCell = cellAt(entryIndex);
        if (workspace.subComponentIdentifiers[seedCell] != 0U) {
            continue;
        }
        const std::uint32_t subComponentIdentifier = static_cast<std::uint32_t>(subComponentCount + 1U);
        std::size_t queueHead = packedCount;
        std::size_t queueTail = packedCount;
        workspace.subComponentIdentifiers[seedCell] = subComponentIdentifier;
        workspace.subComponentBreadthFirstQueue[queueTail++] = static_cast<std::uint32_t>(seedCell);
        double subComponentQuantity = 0.0;
        double subComponentMassArea = 0.0;
        while (queueHead < queueTail) {
            const std::uint32_t cellIndex = workspace.subComponentBreadthFirstQueue[queueHead++];
            const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
            const double area = grid.cellAreasSquareMeters[cellIndex];
            subComponentQuantity += inputColumnValues[cellIndex] * area;
            subComponentMassArea += cellMass * area;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t stencilBase = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                double edgeConductance = 0.0;
                const double edgeFourier = computeMantleDiffusionEdgeFourier(
                    grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses, workspace,
                    grid.cellIncidentEdgeIndices[cellIndex][slot], edgeConductance);
                if (edgeFourier <= activeWeakBridgeThreshold) {
                    continue;
                }
                const std::uint32_t neighborIndex = workspace.cellStencilNeighbors[stencilBase + slot];
                if (workspace.subComponentIdentifiers[neighborIndex] == 0U) {
                    workspace.subComponentIdentifiers[neighborIndex] = subComponentIdentifier;
                    workspace.subComponentBreadthFirstQueue[queueTail++] = neighborIndex;
                }
            }
        }
        if (!std::isfinite(subComponentQuantity) || !std::isfinite(subComponentMassArea) ||
            subComponentMassArea <= 0.0) {
            return false;
        }
        const double subComponentMean = subComponentQuantity / subComponentMassArea;
        if (!std::isfinite(subComponentMean)) {
            return false;
        }
        double subComponentCapacityAnomalyNormSquared = 0.0;
        double subComponentFieldCapacityNormSquared = 0.0;
        for (std::size_t cursor = packedCount; cursor < queueTail; ++cursor) {
            const std::uint32_t cellIndex = workspace.subComponentBreadthFirstQueue[cursor];
            const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
            const double ratio = hasMasses ? cellMassRatios[cellIndex] : 1.0;
            const double normalizedCapacity = grid.cellAreasSquareMeters[cellIndex] * ratio;
            const double cellSpecific = inputColumnValues[cellIndex] / cellMass;
            const double weightedAnomaly = normalizedCapacity * (cellSpecific - subComponentMean);
            const double weightedField = normalizedCapacity * cellSpecific;
            if (!std::isfinite(weightedAnomaly) || !std::isfinite(weightedField)) {
                return false;
            }
            subComponentCapacityAnomalyNormSquared += weightedAnomaly * weightedAnomaly;
            subComponentFieldCapacityNormSquared += weightedField * weightedField;
        }
        if (!std::isfinite(subComponentCapacityAnomalyNormSquared) ||
            !std::isfinite(subComponentFieldCapacityNormSquared)) {
            return false;
        }
        workspace.subComponentMeanSpecifics[subComponentCount] = subComponentMean;
        workspace.subComponentCapacityAnomalyNormsSquared[subComponentCount] = subComponentCapacityAnomalyNormSquared;
        workspace.subComponentFieldCapacityNormsSquared[subComponentCount] = subComponentFieldCapacityNormSquared;
        packedCount = queueTail;
        ++subComponentCount;
        workspace.subComponentCellOffsets[subComponentCount] = static_cast<std::uint32_t>(packedCount);
    }

    subComponentCountOut = subComponentCount;
    return true;
}

} // namespace derivean::simulation::secularThermal
