// 261 lines. Cohesive conservative 2-layer Boussinesq mantle advection and lateral/vertical transport driver.
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] double computeMaximumAdvectionOutflowRatePerSecond(
    const sphere::VoronoiSphereGrid& grid,
    const std::vector<CompactConvectionEdge>& compactEdges,
    std::span<const double> edgeVelocities,
    double upperToLowerMassRatio,
    std::vector<double>& cellUpperOutflowFluxPerDepth,
    std::vector<double>& cellLowerOutflowFluxPerDepth,
    std::vector<double>& netUpperDivergenceFluxPerDepth
) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = compactEdges.size();

    std::fill(cellUpperOutflowFluxPerDepth.begin(), cellUpperOutflowFluxPerDepth.end(), 0.0);
    std::fill(cellLowerOutflowFluxPerDepth.begin(), cellLowerOutflowFluxPerDepth.end(), 0.0);
    std::fill(netUpperDivergenceFluxPerDepth.begin(), netUpperDivergenceFluxPerDepth.end(), 0.0);

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = compactEdges[edgeIndex];
        const double volumeFluxPerDepth = edge.edgeLengthMeters * edgeVelocities[edgeIndex];
        netUpperDivergenceFluxPerDepth[edge.firstCellIndex] += volumeFluxPerDepth;
        netUpperDivergenceFluxPerDepth[edge.secondCellIndex] -= volumeFluxPerDepth;
        if (volumeFluxPerDepth >= 0.0) {
            cellUpperOutflowFluxPerDepth[edge.firstCellIndex] += volumeFluxPerDepth;
            cellLowerOutflowFluxPerDepth[edge.secondCellIndex] += volumeFluxPerDepth * upperToLowerMassRatio;
        } else {
            const double magnitude = -volumeFluxPerDepth;
            cellUpperOutflowFluxPerDepth[edge.secondCellIndex] += magnitude;
            cellLowerOutflowFluxPerDepth[edge.firstCellIndex] += magnitude * upperToLowerMassRatio;
        }
    }

    double maximumOutflowRatePerSecond = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double verticalFlux = netUpperDivergenceFluxPerDepth[cellIndex];
        if (verticalFlux > 0.0) {
            cellLowerOutflowFluxPerDepth[cellIndex] += verticalFlux * upperToLowerMassRatio;
        } else if (verticalFlux < 0.0) {
            cellUpperOutflowFluxPerDepth[cellIndex] += -verticalFlux;
        }
        const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
        maximumOutflowRatePerSecond = std::max({
            maximumOutflowRatePerSecond,
            cellUpperOutflowFluxPerDepth[cellIndex] * inverseArea,
            cellLowerOutflowFluxPerDepth[cellIndex] * inverseArea,
        });
    }
    return maximumOutflowRatePerSecond;
}

} // namespace

double computeConvectiveOverturningSubstepLimitSeconds(
    const SecularThermalPlanetState& state
) noexcept {
    if (state.grid == nullptr || state.cells.size() != state.grid->totalCellCount ||
        !state.configuration.enableMantleConvection ||
        !std::isfinite(state.configuration.surfaceGravityMetersPerSecondSquared) ||
        state.configuration.surfaceGravityMetersPerSecondSquared <= 0.0 ||
        !std::isfinite(state.rootMeanSquareMantleSpeedMetersPerSecond) ||
        state.rootMeanSquareMantleSpeedMetersPerSecond <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    return (0.40 * mantleViscousShearLengthScaleMeters) / state.rootMeanSquareMantleSpeedMetersPerSecond;
}

bool applyConservativeMantleTransport(
    const sphere::VoronoiSphereGrid& grid,
    const SecularThermalConfiguration& configuration,
    double stepDeltaSeconds,
    double rootMeanSquareMantleSpeedMetersPerSecond,
    double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds,
    std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut,
    std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut,
    MantleConvectionWorkspace& workspace
) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    if (cellCount == 0U ||
        !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        !std::isfinite(rootMeanSquareMantleSpeedMetersPerSecond) || rootMeanSquareMantleSpeedMetersPerSecond < 0.0 ||
        !std::isfinite(upperMantleColumnMassKilogramsPerSquareMeter) || upperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) || lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        startConvectionPotentialsPascals.size() != cellCount ||
        startDynamicViscositiesPascalSeconds.size() != cellCount ||
        upperMantleEnthalpiesInOut.size() != cellCount ||
        lowerMantleEnthalpiesInOut.size() != cellCount ||
        upperMantleTemperaturesInOut.size() != cellCount ||
        lowerMantleTemperaturesInOut.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(startConvectionPotentialsPascals[cellIndex]) ||
            !std::isfinite(startDynamicViscositiesPascalSeconds[cellIndex]) ||
            !std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(upperMantleTemperaturesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleTemperaturesInOut[cellIndex])) {
            return false;
        }
    }

    prepareMantleConvectionWorkspace(grid, workspace);
    const double inverseUpperColumnMass = 1.0 / upperMantleColumnMassKilogramsPerSquareMeter;
    const double inverseLowerColumnMass = 1.0 / lowerMantleColumnMassKilogramsPerSquareMeter;
    const double upperToLowerMassRatio =
        upperMantleColumnMassKilogramsPerSquareMeter * inverseLowerColumnMass;
    const bool convectionActive = configuration.enableMantleConvection &&
        std::isfinite(configuration.surfaceGravityMetersPerSecondSquared) &&
        configuration.surfaceGravityMetersPerSecondSquared > 0.0;

    // 1. Mass-consistent 2-layer Boussinesq upwind advection (exact enthalpy conservation & maximum principle).
    if (convectionActive) {
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = workspace.compactEdges[edgeIndex];
            workspace.edgeHorizontalVelocitiesMetersPerSecond[edgeIndex] =
                computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
                    startConvectionPotentialsPascals[edge.firstCellIndex],
                    startConvectionPotentialsPascals[edge.secondCellIndex],
                    startDynamicViscositiesPascalSeconds[edge.firstCellIndex],
                    startDynamicViscositiesPascalSeconds[edge.secondCellIndex],
                    edge.inverseCenterDistancePerMeter
                );
        }

        const double maximumAdvectionRate = computeMaximumAdvectionOutflowRatePerSecond(
            grid,
            workspace.compactEdges,
            workspace.edgeHorizontalVelocitiesMetersPerSecond,
            upperToLowerMassRatio,
            workspace.cellOutflowUpperFluxPerDepthSquareMetersPerSecond,
            workspace.cellOutflowLowerFluxPerDepthSquareMetersPerSecond,
            workspace.netUpperOutflowFluxPerDepthSquareMetersPerSecond
        );
        if (!std::isfinite(maximumAdvectionRate)) {
            return false;
        }
        if (maximumAdvectionRate > 0.0) {
            const double requiredSubcycles =
                (maximumAdvectionRate * stepDeltaSeconds) / mantleConvectionMaximumCourantNumber;
            if (!std::isfinite(requiredSubcycles) ||
                requiredSubcycles > static_cast<double>(mantleMaximumAdvectionSubcycles)) {
                return false;
            }
            const std::size_t subcycleCount = std::max<std::size_t>(
                1U, static_cast<std::size_t>(std::ceil(requiredSubcycles)));
            const double subcycleDeltaSeconds = stepDeltaSeconds / static_cast<double>(subcycleCount);

            for (std::size_t subcycle = 0U; subcycle < subcycleCount; ++subcycle) {
                for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    workspace.upperSpecificEnthalpies[cellIndex] =
                        upperMantleEnthalpiesInOut[cellIndex] * inverseUpperColumnMass;
                    workspace.lowerSpecificEnthalpies[cellIndex] =
                        lowerMantleEnthalpiesInOut[cellIndex] * inverseLowerColumnMass;
                    workspace.upperEnergyDeltasJoules[cellIndex] = 0.0;
                    workspace.lowerEnergyDeltasJoules[cellIndex] = 0.0;
                }

                for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
                    const auto& edge = workspace.compactEdges[edgeIndex];
                    const double upperMassRate = upperMantleColumnMassKilogramsPerSquareMeter *
                        edge.edgeLengthMeters * workspace.edgeHorizontalVelocitiesMetersPerSecond[edgeIndex];
                    const double upperDonorEnthalpy = upperMassRate >= 0.0
                        ? workspace.upperSpecificEnthalpies[edge.firstCellIndex]
                        : workspace.upperSpecificEnthalpies[edge.secondCellIndex];
                    const double upperTransferJoules = upperMassRate * upperDonorEnthalpy * subcycleDeltaSeconds;
                    workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= upperTransferJoules;
                    workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += upperTransferJoules;

                    const double lowerDonorEnthalpy = upperMassRate >= 0.0
                        ? workspace.lowerSpecificEnthalpies[edge.secondCellIndex]
                        : workspace.lowerSpecificEnthalpies[edge.firstCellIndex];
                    const double lowerTransferJoules = (-upperMassRate) * lowerDonorEnthalpy * subcycleDeltaSeconds;
                    workspace.lowerEnergyDeltasJoules[edge.firstCellIndex] -= lowerTransferJoules;
                    workspace.lowerEnergyDeltasJoules[edge.secondCellIndex] += lowerTransferJoules;
                }

                for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    const double verticalMassRate = upperMantleColumnMassKilogramsPerSquareMeter *
                        workspace.netUpperOutflowFluxPerDepthSquareMetersPerSecond[cellIndex];
                    const double verticalDonorEnthalpy = verticalMassRate >= 0.0
                        ? workspace.lowerSpecificEnthalpies[cellIndex]
                        : workspace.upperSpecificEnthalpies[cellIndex];
                    const double verticalTransferJoules =
                        verticalMassRate * verticalDonorEnthalpy * subcycleDeltaSeconds;
                    workspace.upperEnergyDeltasJoules[cellIndex] += verticalTransferJoules;
                    workspace.lowerEnergyDeltasJoules[cellIndex] -= verticalTransferJoules;

                    const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
                    upperMantleEnthalpiesInOut[cellIndex] +=
                        workspace.upperEnergyDeltasJoules[cellIndex] * inverseArea;
                    lowerMantleEnthalpiesInOut[cellIndex] +=
                        workspace.lowerEnergyDeltasJoules[cellIndex] * inverseArea;
                }
            }
        }
    }

    // 2a. Conservative Fourier molecular lateral thermal conduction (true temperature gradient, mush-safe).
    if (!applyConservativeMantleMolecularLateralConduction(
            grid,
            stepDeltaSeconds,
            upperMantleColumnMassKilogramsPerSquareMeter,
            lowerMantleColumnMassKilogramsPerSquareMeter,
            upperMantleEnthalpiesInOut,
            lowerMantleEnthalpiesInOut,
            upperMantleTemperaturesInOut,
            lowerMantleTemperaturesInOut,
            workspace)) {
        return false;
    }

    // 2b. Conservative Prandtl mixing-length eddy enthalpy diffusion (vanishes identically at zero flow).
    const double eddyDiffusivity = computeMantleEddyLateralDiffusivitySquareMetersPerSecond(
        rootMeanSquareMantleSpeedMetersPerSecond,
        configuration.enableMantleConvection,
        configuration.surfaceGravityMetersPerSecondSquared
    );
    if (eddyDiffusivity > 0.0 &&
        !applyConservativeMantleLateralDiffusion(
            grid, eddyDiffusivity * stepDeltaSeconds, upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut, workspace)) {
        return false;
    }

    // 3. Exact implicit 2nd-law pairwise vertical mixing (Fourier + Rayleigh-Benard + magma-ocean mixing).
    return applyConservativeMantleVerticalMixing(
        cellCount,
        configuration,
        stepDeltaSeconds,
        upperMantleColumnMassKilogramsPerSquareMeter,
        lowerMantleColumnMassKilogramsPerSquareMeter,
        startDynamicViscositiesPascalSeconds,
        upperMantleEnthalpiesInOut,
        lowerMantleEnthalpiesInOut,
        upperMantleTemperaturesInOut,
        lowerMantleTemperaturesInOut
    );
}

} // namespace derivean::simulation::secularThermal
