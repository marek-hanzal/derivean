#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ProjectMantleSpecificFieldBounds.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"
#include "secular-thermal/fn/ValidateDualLayerMantleFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {
namespace {

[[nodiscard]] bool diffuseColumnQuantityIntoBuffer(
    const sphere::VoronoiSphereGrid& grid, double diffusionLengthSquaredMetersSquared, double baseFourierNumber,
    std::span<const double> columnMasses, double massRatioSpan, std::span<const double> cellMassRatios,
    bool reuseWeightedOperator, double implicitRelativeTolerance, std::span<const double> inputColumnValues,
    std::span<double> outputColumnValues, MantleConvectionWorkspace& workspace,
    bool* builtWeightedOperatorOut = nullptr) noexcept {
    if (builtWeightedOperatorOut != nullptr) {
        *builtWeightedOperatorOut = false;
    }
    const std::size_t cellCount = grid.totalCellCount;
    const bool hasMasses = !columnMasses.empty();
    if (cellCount == 0U || diffusionLengthSquaredMetersSquared <= 0.0) {
        std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
        return true;
    }

    double minimumSpecific = inputColumnValues[0U] / (hasMasses ? columnMasses[0U] : 1.0);
    double maximumSpecific = minimumSpecific;
    double totalQuantity = 0.0;
    double totalMassArea = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double columnValue = inputColumnValues[cellIndex];
        if (!std::isfinite(columnValue)) {
            return false;
        }
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double specificValue = columnValue / cellMass;
        minimumSpecific = std::min(minimumSpecific, specificValue);
        maximumSpecific = std::max(maximumSpecific, specificValue);
        totalQuantity += columnValue * grid.cellAreasSquareMeters[cellIndex];
        totalMassArea += cellMass * grid.cellAreasSquareMeters[cellIndex];
    }
    if (maximumSpecific <= minimumSpecific || totalMassArea <= 0.0) {
        std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
        return true;
    }
    const double meanSpecific = totalQuantity / totalMassArea;
    if (maximumSpecific - minimumSpecific <= 1.0e-12 * std::max(std::abs(meanSpecific), 1.0)) {
        std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
        return true;
    }
    const double effectiveFourier = baseFourierNumber * massRatioSpan;
    constexpr double maximumExplicitFourierNumber = 6.0 * mantleConvectionMaximumCourantNumber;

    if (std::isfinite(effectiveFourier) && effectiveFourier <= maximumExplicitFourierNumber) {
        std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
        const std::size_t explicitSubcycles =
            effectiveFourier > 0.0
                ? std::max<std::size_t>(
                      1U, static_cast<std::size_t>(std::ceil(effectiveFourier / mantleConvectionMaximumCourantNumber)))
                : 1U;
        const double subcycleLengthSquared =
            diffusionLengthSquaredMetersSquared / static_cast<double>(explicitSubcycles);
        for (std::size_t subcycle = 0U; subcycle < explicitSubcycles; ++subcycle) {
            std::fill(workspace.upperEnergyDeltasJoules.begin(), workspace.upperEnergyDeltasJoules.end(), 0.0);
            for (const auto& edge : workspace.compactEdges) {
                const double firstMass = hasMasses ? columnMasses[edge.firstCellIndex] : 1.0;
                const double secondMass = hasMasses ? columnMasses[edge.secondCellIndex] : 1.0;
                const double edgeMeanMass = 0.5 * (firstMass + secondMass);
                const double firstSpecific = outputColumnValues[edge.firstCellIndex] / firstMass;
                const double secondSpecific = outputColumnValues[edge.secondCellIndex] / secondMass;
                const double flux =
                    subcycleLengthSquared * edgeMeanMass * edge.edgeGeometryRatio * (firstSpecific - secondSpecific);
                workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= flux;
                workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += flux;
            }
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                outputColumnValues[cellIndex] +=
                    workspace.upperEnergyDeltasJoules[cellIndex] * grid.cellInverseAreasPerSquareMeter[cellIndex];
            }
        }
        return true;
    }

    if (!std::isfinite(effectiveFourier) || effectiveFourier > 1.0e10) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            outputColumnValues[cellIndex] = meanSpecific * (hasMasses ? columnMasses[cellIndex] : 1.0);
        }
        return true;
    }

    const double initialGuessScale = effectiveFourier > 1.0 ? 0.0 : 1.0;
    double rightHandSideNormSquared = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double ratio = hasMasses ? cellMassRatios[cellIndex] : 1.0;
        const double anomaly = (inputColumnValues[cellIndex] / cellMass) - meanSpecific;
        const double weightedAnomaly = grid.cellAreasSquareMeters[cellIndex] * ratio * anomaly;
        workspace.helmholtzRightHandSide[cellIndex] = weightedAnomaly;
        workspace.helmholtzSolution[cellIndex] = initialGuessScale * anomaly;
        rightHandSideNormSquared += weightedAnomaly * weightedAnomaly;
    }
    if (rightHandSideNormSquared <= 0.0) {
        std::copy(inputColumnValues.begin(), inputColumnValues.end(), outputColumnValues.begin());
        return true;
    }

    if (!solveScreenedSphericalHelmholtz(grid, workspace, diffusionLengthSquaredMetersSquared,
                                         implicitRelativeTolerance, mantleImplicitDiffusionMaximumIterations,
                                         workspace.helmholtzRightHandSide, rightHandSideNormSquared,
                                         workspace.helmholtzSolution, cellMassRatios, reuseWeightedOperator)) {
        return false;
    }
    if (builtWeightedOperatorOut != nullptr && !cellMassRatios.empty()) {
        *builtWeightedOperatorOut = true;
    }

    std::fill(workspace.upperEnergyDeltasJoules.begin(), workspace.upperEnergyDeltasJoules.end(), 0.0);
    for (const auto& edge : workspace.compactEdges) {
        const double edgeMeanMass =
            hasMasses ? 0.5 * (columnMasses[edge.firstCellIndex] + columnMasses[edge.secondCellIndex]) : 1.0;
        const double flux =
            diffusionLengthSquaredMetersSquared * edgeMeanMass * edge.edgeGeometryRatio *
            (workspace.helmholtzSolution[edge.firstCellIndex] - workspace.helmholtzSolution[edge.secondCellIndex]);
        workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= flux;
        workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += flux;
    }

    bool requiresBoundProjection = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double updatedColumn = inputColumnValues[cellIndex] + workspace.upperEnergyDeltasJoules[cellIndex] *
                                                                        grid.cellInverseAreasPerSquareMeter[cellIndex];
        if (!std::isfinite(updatedColumn)) {
            return false;
        }
        outputColumnValues[cellIndex] = updatedColumn;
        const double updatedSpecific = updatedColumn / cellMass;
        if (updatedSpecific < minimumSpecific || updatedSpecific > maximumSpecific) {
            requiresBoundProjection = true;
        }
    }
    if (requiresBoundProjection) {
        projectMantleSpecificFieldOntoBounds(grid, columnMasses, minimumSpecific, maximumSpecific, outputColumnValues);
    }
    return true;
}

} // namespace

bool applyConservativeMantleLateralDiffusion(
    const sphere::VoronoiSphereGrid& grid, double diffusionLengthSquaredMetersSquared,
    std::span<const double> upperMantleColumnMasses, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut, std::span<double> lowerMantleRadiogenicMassesInOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    bool diffuseRadiogenic = false;
    if (cellCount == 0U || grid.totalSurfaceAreaSquareMeters <= 0.0 || upperMantleColumnMasses.size() != cellCount ||
        upperMantleEnthalpiesInOut.size() != cellCount || lowerMantleEnthalpiesInOut.size() != cellCount ||
        workspace.preparedGridPointer != &grid || !std::isfinite(diffusionLengthSquaredMetersSquared) ||
        diffusionLengthSquaredMetersSquared < 0.0 ||
        !areOptionalRadiogenicSpansValid(cellCount, upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut,
                                         diffuseRadiogenic)) {
        return false;
    }

    double minimumUpperMass = upperMantleColumnMasses[0U];
    double maximumUpperMass = minimumUpperMass;
    double meanUpperMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellMass = upperMantleColumnMasses[cellIndex];
        if (!std::isfinite(cellMass) || cellMass <= 0.0 || !std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex])) {
            return false;
        }
        minimumUpperMass = std::min(minimumUpperMass, cellMass);
        maximumUpperMass = std::max(maximumUpperMass, cellMass);
        meanUpperMass += cellMass * grid.cellAreasSquareMeters[cellIndex];
    }
    if (diffusionLengthSquaredMetersSquared == 0.0) {
        return true;
    }
    meanUpperMass /= grid.totalSurfaceAreaSquareMeters;
    const double inverseMeanUpperMass = 1.0 / meanUpperMass;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        workspace.upperMassRatios[cellIndex] = upperMantleColumnMasses[cellIndex] * inverseMeanUpperMass;
    }

    const double baseFourierNumber =
        diffusionLengthSquaredMetersSquared * workspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const double upperMassRatioSpan = maximumUpperMass / minimumUpperMass;
    // Solve upper-layer fields together and lower-layer fields together so weighted & unit Helmholtz diagonals reuse.
    // Exact edge-flux reconstruction conserves HPE to machine precision regardless of CG stopping tolerance, so 1e-6
    // relative PDE accuracy on radiogenic tracer smoothing cuts CG iterations cleanly with zero conservation loss.
    constexpr double radiogenicImplicitDiffusionRelativeTolerance = 1.0e-6;
    const bool upperMassUniform = (maximumUpperMass - minimumUpperMass) <= 1.0e-12 * meanUpperMass;
    const std::span<const double> upperMassSpan =
        upperMassUniform ? std::span<const double>{} : upperMantleColumnMasses;
    const std::span<const double> upperRatioSpan =
        upperMassUniform ? std::span<const double>{} : workspace.upperMassRatios;
    const double upperSpanFactor = upperMassUniform ? 1.0 : upperMassRatioSpan;
    // Invalidate any cached weighted Helmholtz matrix from a prior mass distribution before solving this step;
    // reuse it on the radiogenic pass ONLY when the enthalpy pass actually rebuilt it for these masses.
    workspace.cachedWeightedDiagonalLengthSquared = -1.0;
    bool builtWeightedUpperOperator = false;
    if (!diffuseColumnQuantityIntoBuffer(grid, diffusionLengthSquaredMetersSquared, baseFourierNumber, upperMassSpan,
                                         upperSpanFactor, upperRatioSpan, false,
                                         mantleImplicitDiffusionRelativeTolerance, upperMantleEnthalpiesInOut,
                                         workspace.upperSpecificEnthalpies, workspace, &builtWeightedUpperOperator) ||
        (diffuseRadiogenic &&
         !diffuseColumnQuantityIntoBuffer(
             grid, diffusionLengthSquaredMetersSquared, baseFourierNumber, upperMassSpan, upperSpanFactor,
             upperRatioSpan, builtWeightedUpperOperator, radiogenicImplicitDiffusionRelativeTolerance,
             upperMantleRadiogenicMassesInOut, workspace.upperSpecificRadiogenic, workspace)) ||
        !diffuseColumnQuantityIntoBuffer(grid, diffusionLengthSquaredMetersSquared, baseFourierNumber, {}, 1.0, {},
                                         false, mantleImplicitDiffusionRelativeTolerance, lowerMantleEnthalpiesInOut,
                                         workspace.lowerSpecificEnthalpies, workspace) ||
        (diffuseRadiogenic && !diffuseColumnQuantityIntoBuffer(
                                  grid, diffusionLengthSquaredMetersSquared, baseFourierNumber, {}, 1.0, {}, false,
                                  radiogenicImplicitDiffusionRelativeTolerance, lowerMantleRadiogenicMassesInOut,
                                  workspace.lowerSpecificRadiogenic, workspace))) {
        return false;
    }

    std::copy(workspace.upperSpecificEnthalpies.begin(), workspace.upperSpecificEnthalpies.end(),
              upperMantleEnthalpiesInOut.begin());
    std::copy(workspace.lowerSpecificEnthalpies.begin(), workspace.lowerSpecificEnthalpies.end(),
              lowerMantleEnthalpiesInOut.begin());
    if (diffuseRadiogenic) {
        std::copy(workspace.upperSpecificRadiogenic.begin(), workspace.upperSpecificRadiogenic.end(),
                  upperMantleRadiogenicMassesInOut.begin());
        std::copy(workspace.lowerSpecificRadiogenic.begin(), workspace.lowerSpecificRadiogenic.end(),
                  lowerMantleRadiogenicMassesInOut.begin());
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
