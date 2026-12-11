#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::secularThermal {

bool evaluateCandidateMantleConvectionPotential(const sphere::VoronoiSphereGrid& grid,
                                                const SecularThermalConfiguration& configuration,
                                                std::span<const double> upperMantleTemperaturesKelvin,
                                                std::span<const double> lowerMantleTemperaturesKelvin,
                                                std::span<const double> initialConvectionPotentialsPascals,
                                                MantleConvectionWorkspace& workspace, bool& hasActiveFlowOut) {
    hasActiveFlowOut = false;
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 || upperMantleTemperaturesKelvin.size() != cellCount ||
        lowerMantleTemperaturesKelvin.size() != cellCount || initialConvectionPotentialsPascals.size() != cellCount) {
        return false;
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleTemperaturesKelvin[cellIndex]) ||
            !std::isfinite(lowerMantleTemperaturesKelvin[cellIndex]) ||
            !std::isfinite(initialConvectionPotentialsPascals[cellIndex])) {
            return false;
        }
    }

    const double surfaceGravity = configuration.surfaceGravityMetersPerSecondSquared;
    if (!std::isfinite(surfaceGravity)) {
        return false;
    }
    if (!configuration.enableMantleConvection || surfaceGravity <= 0.0) {
        return true;
    }

    prepareMantleConvectionWorkspace(grid, workspace);

    // 1. Compute mass-weighted column thermal buoyancy anomaly B_i (Pa) relative to planetary mean.
    double weightedBulkTemperatureSum = 0.0;
    double minimumBulkTemperature = std::numeric_limits<double>::infinity();
    double maximumBulkTemperature = -std::numeric_limits<double>::infinity();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double bulkTemperature = upperMantleMassFraction * upperMantleTemperaturesKelvin[cellIndex] +
                                       lowerMantleMassFraction * lowerMantleTemperaturesKelvin[cellIndex];
        minimumBulkTemperature = std::min(minimumBulkTemperature, bulkTemperature);
        maximumBulkTemperature = std::max(maximumBulkTemperature, bulkTemperature);
        weightedBulkTemperatureSum += bulkTemperature * grid.cellAreasSquareMeters[cellIndex];
    }
    const double meanBulkTemperatureKelvin = weightedBulkTemperatureSum / grid.totalSurfaceAreaSquareMeters;

    const double buoyancyPressurePerKelvin = upperMantleReferenceDensityKilogramsPerCubicMeter * surfaceGravity *
                                             mantleThermalExpansivityPerKelvin * mantleTotalThicknessMeters;
    if (!std::isfinite(weightedBulkTemperatureSum) || !std::isfinite(meanBulkTemperatureKelvin) ||
        !std::isfinite(buoyancyPressurePerKelvin)) {
        return false;
    }
    if (buoyancyPressurePerKelvin <= 0.0 || maximumBulkTemperature <= minimumBulkTemperature) {
        return true;
    }

    double rightHandSideNormSquared = 0.0;
    double maximumBuoyancyMagnitudePascals = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double bulkTemperature = upperMantleMassFraction * upperMantleTemperaturesKelvin[cellIndex] +
                                       lowerMantleMassFraction * lowerMantleTemperaturesKelvin[cellIndex];
        const double buoyancyPascals = buoyancyPressurePerKelvin * (bulkTemperature - meanBulkTemperatureKelvin);
        const double weightedSource = grid.cellAreasSquareMeters[cellIndex] * buoyancyPascals;
        if (!std::isfinite(buoyancyPascals) || !std::isfinite(weightedSource)) {
            return false;
        }
        maximumBuoyancyMagnitudePascals = std::max(maximumBuoyancyMagnitudePascals, std::abs(buoyancyPascals));
        workspace.helmholtzRightHandSide[cellIndex] = weightedSource;
        workspace.helmholtzSolution[cellIndex] = initialConvectionPotentialsPascals[cellIndex];
        rightHandSideNormSquared += weightedSource * weightedSource;
    }

    if (!std::isfinite(rightHandSideNormSquared)) {
        return false;
    }
    if (maximumBuoyancyMagnitudePascals <= 1.0e-9 || rightHandSideNormSquared <= 0.0) {
        return true;
    }

    // 2. Solve SPD spherical scalar Brinkman momentum balance (A - L_visc^2 * Laplacian) * Phi = A * B.
    constexpr double shearLengthSquared = mantleViscousShearLengthScaleMeters * mantleViscousShearLengthScaleMeters;
    const bool converged =
        solveScreenedSphericalHelmholtz(grid, workspace, shearLengthSquared, mantleConvectionPotentialRelativeTolerance,
                                        mantleConvectionPotentialMaximumIterations, workspace.helmholtzRightHandSide,
                                        rightHandSideNormSquared, workspace.helmholtzSolution);
    if (!converged) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(workspace.helmholtzSolution[cellIndex])) {
            return false;
        }
    }
    hasActiveFlowOut = true;
    return true;
}

void commitMantleConvectionVelocityField(SecularThermalPlanetState& state, const MantleConvectionWorkspace& workspace,
                                         bool hasActiveFlow) noexcept {
    if (state.grid == nullptr) {
        return;
    }
    reconstructMantleConvectionVelocityField(*state.grid, workspace, hasActiveFlow, state.cells,
                                             state.rootMeanSquareMantleSpeedMetersPerSecond,
                                             state.maximumMantleSpeedMetersPerSecond);
    if (!hasActiveFlow) {
        state.maximumMantleUpwellingVelocityMetersPerSecond = 0.0;
        state.maximumMantleDownwellingVelocityMetersPerSecond = 0.0;
        state.upwellingAreaFraction = 0.0;
        state.activePlumeCount = 0U;
    }
}

bool solveMantleConvectionVelocityField(SecularThermalPlanetState& state, MantleConvectionWorkspace& workspace) {
    if (state.grid == nullptr || state.cells.size() != state.grid->totalCellCount ||
        !std::isfinite(state.grid->totalSurfaceAreaSquareMeters) || state.grid->totalSurfaceAreaSquareMeters <= 0.0) {
        return false;
    }

    const std::size_t cellCount = state.cells.size();
    std::vector<double> upperTemperatures(cellCount, 0.0);
    std::vector<double> lowerTemperatures(cellCount, 0.0);
    std::vector<double> initialPotentials(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        upperTemperatures[cellIndex] = cell.mantlePotentialTemperatureKelvin;
        lowerTemperatures[cellIndex] = cell.lowerMantlePotentialTemperatureKelvin;
        initialPotentials[cellIndex] = cell.mantleConvectionPotentialPascals;
    }

    bool hasActiveFlow = false;
    if (!evaluateCandidateMantleConvectionPotential(*state.grid, state.configuration, upperTemperatures,
                                                    lowerTemperatures, initialPotentials, workspace, hasActiveFlow)) {
        return false;
    }
    commitMantleConvectionVelocityField(state, workspace, hasActiveFlow);
    return true;
}

} // namespace derivean::simulation::secularThermal
