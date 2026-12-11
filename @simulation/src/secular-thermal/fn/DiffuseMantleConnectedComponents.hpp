#pragma once

#include "secular-thermal/fn/SolveAndCommitMantleDiffusionComponent.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"
#include "secular-thermal/fn/VerifyMantleDiffusionSolution.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::secularThermal {

// Traverses one connected component over positive-diffusivity edges starting from `seedCell` into
// `workspace.componentBreadthFirstQueue[0..queueTail)` and returns the contiguous slice of member cell indices.
[[nodiscard]] inline std::span<const std::uint32_t> collectMantleDiffusionConnectedComponent(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::size_t seedCell, std::uint32_t componentIdentifier, MantleConvectionWorkspace& workspace) noexcept {
    std::size_t queueHead = 0U;
    std::size_t queueTail = 0U;
    workspace.cellComponentIdentifiers[seedCell] = componentIdentifier;
    workspace.componentBreadthFirstQueue[queueTail++] = static_cast<std::uint32_t>(seedCell);
    while (queueHead < queueTail) {
        const std::uint32_t cellIndex = workspace.componentBreadthFirstQueue[queueHead++];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        const std::size_t stencilBase = static_cast<std::size_t>(cellIndex) * 6U;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            if (edgeDiffusionLengthSquaredMetersSquared[grid.cellIncidentEdgeIndices[cellIndex][slot]] <= 0.0) {
                continue;
            }
            const std::uint32_t neighborIndex = workspace.cellStencilNeighbors[stencilBase + slot];
            if (workspace.cellComponentIdentifiers[neighborIndex] == 0U) {
                workspace.cellComponentIdentifiers[neighborIndex] = componentIdentifier;
                workspace.componentBreadthFirstQueue[queueTail++] = neighborIndex;
            }
        }
    }
    return {workspace.componentBreadthFirstQueue.data(), queueTail};
}

// Normalizes upper-mantle mass ratios strictly within each connected component over positive-diffusivity edges so
// disconnected remote mass changes never perturb an isolated component's operator arithmetic by even 1 ULP.
[[nodiscard]] inline bool populatePerComponentMassRatios(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> columnMasses, MantleConvectionWorkspace& workspace) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    std::fill(workspace.cellComponentIdentifiers.begin(), workspace.cellComponentIdentifiers.end(), 0U);
    std::fill(workspace.upperMassRatios.begin(), workspace.upperMassRatios.end(), 1.0);
    std::uint32_t nextComponentIdentifier = 0U;
    for (std::size_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (workspace.cellLocalFourierNumbers[seedCell] <= 0.0 || workspace.cellComponentIdentifiers[seedCell] != 0U) {
            continue;
        }
        const auto componentCells = collectMantleDiffusionConnectedComponent(
            grid, edgeDiffusionLengthSquaredMetersSquared, seedCell, ++nextComponentIdentifier, workspace);
        double componentMassArea = 0.0;
        double componentArea = 0.0;
        for (const std::uint32_t cellIndex : componentCells) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            componentMassArea += columnMasses[cellIndex] * area;
            componentArea += area;
        }
        if (!std::isfinite(componentMassArea) || !std::isfinite(componentArea) || componentArea <= 0.0 ||
            componentMassArea <= 0.0) {
            return false;
        }
        const double inverseComponentMeanMass = componentArea / componentMassArea;
        if (!std::isfinite(inverseComponentMeanMass) || inverseComponentMeanMass <= 0.0) {
            return false;
        }
        for (const std::uint32_t cellIndex : componentCells) {
            const double ratio = columnMasses[cellIndex] * inverseComponentMeanMass;
            if (!std::isfinite(ratio) || ratio <= 0.0) {
                return false;
            }
            workspace.upperMassRatios[cellIndex] = ratio;
        }
    }
    return true;
}

// Partitions active cells into connected components over positive-diffusivity edges and solves each component
// independently via O(|C|) delta-form Jacobi-PCG on its own normalized mass scale, mean, bounds, local residual, and
// strong-subcomponent conservation budget while leaving quiescent zero-diffusivity cells bit-for-bit untouched.
[[nodiscard]] inline bool diffuseMantleConnectedComponents(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> columnMasses, bool reuseWeightedOperator, double implicitRelativeTolerance,
    std::span<const double> inputColumnValues, std::span<double> outputColumnValues,
    MantleConvectionWorkspace& workspace, bool* builtWeightedOperatorOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const bool hasMasses = !columnMasses.empty();
    if (hasMasses &&
        !populatePerComponentMassRatios(grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses, workspace)) {
        return false;
    }
    const std::span<const double> cellMassRatios =
        hasMasses ? std::span<const double>{workspace.upperMassRatios} : std::span<const double>{};

    std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
    std::fill(workspace.cellComponentIdentifiers.begin(), workspace.cellComponentIdentifiers.end(), 0U);
    std::fill(workspace.helmholtzSolution.begin(), workspace.helmholtzSolution.end(), 0.0);
    std::fill(workspace.helmholtzSearchDirection.begin(), workspace.helmholtzSearchDirection.end(), 0.0);

    bool operatorPrepared = false;
    std::uint32_t nextComponentIdentifier = 0U;
    for (std::size_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (workspace.cellLocalFourierNumbers[seedCell] <= 0.0 || workspace.cellComponentIdentifiers[seedCell] != 0U) {
            continue;
        }
        const auto componentCells = collectMantleDiffusionConnectedComponent(
            grid, edgeDiffusionLengthSquaredMetersSquared, seedCell, ++nextComponentIdentifier, workspace);
        double componentMinimum = inputColumnValues[seedCell] / (hasMasses ? columnMasses[seedCell] : 1.0);
        double componentMaximum = componentMinimum;
        double componentQuantity = 0.0;
        double componentMassArea = 0.0;
        double componentMinimumCapacity = std::numeric_limits<double>::infinity();
        double componentMinimumEdgeConductance = std::numeric_limits<double>::infinity();

        for (const std::uint32_t cellIndex : componentCells) {
            const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
            const double cellCapacity = cellMass * grid.cellAreasSquareMeters[cellIndex];
            const double specificValue = inputColumnValues[cellIndex] / cellMass;
            componentMinimum = std::min(componentMinimum, specificValue);
            componentMaximum = std::max(componentMaximum, specificValue);
            componentQuantity += inputColumnValues[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
            componentMassArea += cellCapacity;
            componentMinimumCapacity = std::min(componentMinimumCapacity, cellCapacity);
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const std::size_t stencilBase = static_cast<std::size_t>(cellIndex) * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const double edgeLengthSquared = edgeDiffusionLengthSquaredMetersSquared[edgeIndex];
                if (edgeLengthSquared <= 0.0) {
                    continue;
                }
                const std::uint32_t neighborIndex = workspace.cellStencilNeighbors[stencilBase + slot];
                const double neighborMass = hasMasses ? columnMasses[neighborIndex] : 1.0;
                const double edgeConductance = edgeLengthSquared * 0.5 * (cellMass + neighborMass) *
                                               workspace.compactEdges[edgeIndex].edgeGeometryRatio;
                if (!std::isfinite(edgeConductance) || edgeConductance <= 0.0) {
                    return false;
                }
                componentMinimumEdgeConductance = std::min(componentMinimumEdgeConductance, edgeConductance);
            }
        }
        if (!std::isfinite(componentQuantity) || !std::isfinite(componentMassArea) || componentMassArea <= 0.0) {
            return false;
        }
        const double componentMean = componentQuantity / componentMassArea;
        if (!std::isfinite(componentMean)) {
            return false;
        }
        // Exact uniformity short-circuit only (no relative span floor that could let a weak bridge jump-activate).
        if (componentMaximum <= componentMinimum) {
            continue;
        }
        // Exact capacity-weighted spanning-tree Poincare equilibrium collapse bound (< 1e-11 pointwise error on any
        // connected graph topology and any positive capacity distribution).
        if (satisfiesAsymptoticEquilibriumCollapseBound(componentCells.size(), componentMinimumEdgeConductance,
                                                        componentMassArea, componentMinimumCapacity)) {
            for (const std::uint32_t cellIndex : componentCells) {
                const double collapsed = componentMean * (hasMasses ? columnMasses[cellIndex] : 1.0);
                if (!std::isfinite(collapsed)) {
                    return false;
                }
                outputColumnValues[cellIndex] = collapsed;
            }
            continue;
        }
        if (!operatorPrepared) {
            if (!prepareWeightedSphericalHelmholtzOperator(grid, workspace, 1.0, cellMassRatios,
                                                           edgeDiffusionLengthSquaredMetersSquared,
                                                           reuseWeightedOperator)) {
                return false;
            }
            operatorPrepared = true;
            if (builtWeightedOperatorOut != nullptr) {
                *builtWeightedOperatorOut = true;
            }
        }
        if (!solveAndCommitMantleDiffusionComponent(grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses,
                                                    cellMassRatios, implicitRelativeTolerance, inputColumnValues,
                                                    outputColumnValues, workspace, componentCells, componentMean,
                                                    componentMassArea, componentMinimum, componentMaximum)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
