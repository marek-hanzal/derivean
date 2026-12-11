#pragma once

#include "secular-thermal/fn/DiffuseMantleConnectedComponents.hpp"
#include "secular-thermal/fn/SolveAndCommitMantleDiffusionComponent.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"
#include "secular-thermal/fn/VerifyMantleDiffusionSolution.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>

namespace derivean::simulation::secularThermal {

// Applies unified implicit backward-Euler conservative diffusion `(C + L) * deltaS = -L * s^n` to one column-integrated
// scalar field across SCVT edges using symmetric non-negative per-edge diffusion lengths l_e^2 = kappa_eddy,e * dt:
// - Fast single-component full-sphere solve when every edge carries positive diffusivity (minimumEdgeConductance > 0);
// - Exact connected-component decomposition with per-component mass normalization
// (DiffuseMantleConnectedComponents.hpp)
//   when any edge is quiescent;
// - Alternating M-matrix Block Gauss-Seidel across strong sub-components when genuine multi-scale weak internal
//   bridges exist (PartitionMantleDiffusionSubComponents.hpp, SolveComponentHelmholtz.hpp,
//   SolveWeaklyBridgedSubComponents.hpp), per-subcomponent conservation closure (CommitMantleDiffusionSolution.hpp),
//   and per-cell conditioning + per-subcomponent written-field PDE verification with Higham (2002) FP64 quantization
//   floor (VerifyMantleDiffusionSolution.hpp), guaranteeing conservation without cross-bridge drift teleportation,
//   continuous weakly-bridged multi-scale diffusion (`Fo_bridge -> 0+`), and verified written-field PDE accuracy
//   (components satisfying the capacity-weighted spanning-tree Poincare bound collapse directly to `s' = mean_C` with
//   proven `< 1e-11` pointwise error on any connected graph topology).
[[nodiscard]] inline bool diffuseSingleMantleColumnField(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> columnMasses, bool reuseWeightedOperator, double implicitRelativeTolerance,
    std::span<const double> inputColumnValues, std::span<double> outputColumnValues,
    MantleConvectionWorkspace& workspace, bool* builtWeightedOperatorOut = nullptr) noexcept {
    if (builtWeightedOperatorOut != nullptr) {
        *builtWeightedOperatorOut = false;
    }
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = workspace.compactEdges.size();
    const bool hasMasses = !columnMasses.empty();
    if (cellCount == 0U) {
        return true;
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(inputColumnValues[cellIndex])) {
            return false;
        }
    }

    std::fill(workspace.cellLocalFourierNumbers.begin(), workspace.cellLocalFourierNumbers.end(), 0.0);
    double minimumEdgeConductance = std::numeric_limits<double>::infinity();
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = workspace.compactEdges[edgeIndex];
        const double firstMass = hasMasses ? columnMasses[edge.firstCellIndex] : 1.0;
        const double secondMass = hasMasses ? columnMasses[edge.secondCellIndex] : 1.0;
        const double edgeConductance = edgeDiffusionLengthSquaredMetersSquared[edgeIndex] * 0.5 *
                                       (firstMass + secondMass) * edge.edgeGeometryRatio;
        if (!std::isfinite(edgeConductance) || edgeConductance < 0.0) {
            return false;
        }
        workspace.cellLocalFourierNumbers[edge.firstCellIndex] += edgeConductance;
        workspace.cellLocalFourierNumbers[edge.secondCellIndex] += edgeConductance;
        minimumEdgeConductance = std::min(minimumEdgeConductance, edgeConductance);
    }

    double maximumLocalFourier = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double localFourier =
            (workspace.cellLocalFourierNumbers[cellIndex] * grid.cellInverseAreasPerSquareMeter[cellIndex]) / cellMass;
        if (!std::isfinite(localFourier)) {
            return false;
        }
        workspace.cellLocalFourierNumbers[cellIndex] = localFourier;
        maximumLocalFourier = std::max(maximumLocalFourier, localFourier);
    }
    if (maximumLocalFourier <= 0.0) {
        std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
        return true;
    }

    if (edgeCount == 0U || minimumEdgeConductance <= 0.0) {
        return diffuseMantleConnectedComponents(grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses,
                                                reuseWeightedOperator, implicitRelativeTolerance, inputColumnValues,
                                                outputColumnValues, workspace, builtWeightedOperatorOut);
    }

    // Fast single-component full-sphere path: every edge carries positive diffusivity.
    double minimumSpecific = inputColumnValues[0U] / (hasMasses ? columnMasses[0U] : 1.0);
    double maximumSpecific = minimumSpecific;
    double totalQuantity = 0.0;
    double totalMassArea = 0.0;
    double minimumCellCapacity = std::numeric_limits<double>::infinity();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double cellCapacity = cellMass * grid.cellAreasSquareMeters[cellIndex];
        const double specificValue = inputColumnValues[cellIndex] / cellMass;
        minimumSpecific = std::min(minimumSpecific, specificValue);
        maximumSpecific = std::max(maximumSpecific, specificValue);
        totalQuantity += inputColumnValues[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
        totalMassArea += cellCapacity;
        minimumCellCapacity = std::min(minimumCellCapacity, cellCapacity);
    }
    if (!std::isfinite(totalQuantity) || !std::isfinite(totalMassArea) || totalMassArea <= 0.0) {
        return false;
    }
    const double meanSpecific = totalQuantity / totalMassArea;
    if (!std::isfinite(meanSpecific)) {
        return false;
    }
    if (maximumSpecific <= minimumSpecific) {
        std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
        return true;
    }
    if (satisfiesAsymptoticEquilibriumCollapseBound(cellCount, minimumEdgeConductance, totalMassArea,
                                                    minimumCellCapacity)) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double collapsed = meanSpecific * (hasMasses ? columnMasses[cellIndex] : 1.0);
            if (!std::isfinite(collapsed)) {
                return false;
            }
            outputColumnValues[cellIndex] = collapsed;
        }
        return true;
    }
    std::span<const double> cellMassRatios{};
    if (hasMasses) {
        const double inverseMeanMass = grid.totalSurfaceAreaSquareMeters / totalMassArea;
        if (!std::isfinite(inverseMeanMass) || inverseMeanMass <= 0.0) {
            return false;
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double ratio = columnMasses[cellIndex] * inverseMeanMass;
            if (!std::isfinite(ratio) || ratio <= 0.0) {
                return false;
            }
            workspace.upperMassRatios[cellIndex] = ratio;
        }
        cellMassRatios = workspace.upperMassRatios;
    }
    if (!prepareWeightedSphericalHelmholtzOperator(grid, workspace, 1.0, cellMassRatios,
                                                   edgeDiffusionLengthSquaredMetersSquared, reuseWeightedOperator)) {
        return false;
    }
    if (builtWeightedOperatorOut != nullptr) {
        *builtWeightedOperatorOut = true;
    }
    return solveAndCommitMantleDiffusionComponent(grid, edgeDiffusionLengthSquaredMetersSquared, columnMasses,
                                                  cellMassRatios, implicitRelativeTolerance, inputColumnValues,
                                                  outputColumnValues, workspace, {}, meanSpecific, totalMassArea,
                                                  minimumSpecific, maximumSpecific);
}

} // namespace derivean::simulation::secularThermal
