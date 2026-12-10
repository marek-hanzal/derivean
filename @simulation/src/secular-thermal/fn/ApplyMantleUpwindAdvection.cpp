#include "secular-thermal/fn/ApplyMantleUpwindAdvection.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] double computeMaximumAdvectionOutflowRatePerSecond(
    const sphere::VoronoiSphereGrid& grid, const std::vector<CompactConvectionEdge>& compactEdges,
    std::span<const double> edgeVelocities, double upperToLowerMassRatio,
    std::vector<double>& cellUpperOutflowFluxPerDepth, std::vector<double>& cellLowerOutflowFluxPerDepth,
    std::vector<double>& netUpperDivergenceFluxPerDepth) noexcept {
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

bool applyConservativeMantleUpwindAdvection(
    const sphere::VoronoiSphereGrid& grid, double stepDeltaSeconds, double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter, std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = workspace.compactEdges.size();
    if (cellCount == 0U || workspace.preparedGridPointer != &grid || workspace.preparedCellCount != cellCount ||
        workspace.preparedEdgeCount != grid.edges.size() || !std::isfinite(stepDeltaSeconds) ||
        stepDeltaSeconds <= 0.0 || !std::isfinite(upperMantleColumnMassKilogramsPerSquareMeter) ||
        upperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) ||
        lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 || startConvectionPotentialsPascals.size() != cellCount ||
        startDynamicViscositiesPascalSeconds.size() != cellCount || upperMantleEnthalpiesInOut.size() != cellCount ||
        lowerMantleEnthalpiesInOut.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(startConvectionPotentialsPascals[cellIndex]) ||
            !std::isfinite(startDynamicViscositiesPascalSeconds[cellIndex]) ||
            startDynamicViscositiesPascalSeconds[cellIndex] <= 0.0 ||
            !std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex])) {
            return false;
        }
    }

    const double inverseUpperColumnMass = 1.0 / upperMantleColumnMassKilogramsPerSquareMeter;
    const double inverseLowerColumnMass = 1.0 / lowerMantleColumnMassKilogramsPerSquareMeter;

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = workspace.compactEdges[edgeIndex];
        workspace.edgeHorizontalVelocitiesMetersPerSecond[edgeIndex] =
            computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
                startConvectionPotentialsPascals[edge.firstCellIndex],
                startConvectionPotentialsPascals[edge.secondCellIndex],
                startDynamicViscositiesPascalSeconds[edge.firstCellIndex],
                startDynamicViscositiesPascalSeconds[edge.secondCellIndex], edge.inverseCenterDistancePerMeter);
    }

    const double maximumAdvectionRate = computeMaximumAdvectionOutflowRatePerSecond(
        grid, workspace.compactEdges, workspace.edgeHorizontalVelocitiesMetersPerSecond,
        upperMantleColumnMassKilogramsPerSquareMeter * inverseLowerColumnMass,
        workspace.cellOutflowUpperFluxPerDepthSquareMetersPerSecond,
        workspace.cellOutflowLowerFluxPerDepthSquareMetersPerSecond,
        workspace.netUpperOutflowFluxPerDepthSquareMetersPerSecond);
    if (!std::isfinite(maximumAdvectionRate)) {
        return false;
    }
    if (maximumAdvectionRate <= 0.0) {
        return true;
    }

    const double requiredSubcycles = (maximumAdvectionRate * stepDeltaSeconds) / mantleConvectionMaximumCourantNumber;
    if (!std::isfinite(requiredSubcycles) || requiredSubcycles > static_cast<double>(mantleMaximumAdvectionSubcycles)) {
        return false;
    }
    const std::size_t subcycleCount = std::max<std::size_t>(1U, static_cast<std::size_t>(std::ceil(requiredSubcycles)));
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
            const double upperMassRate = upperMantleColumnMassKilogramsPerSquareMeter * edge.edgeLengthMeters *
                                         workspace.edgeHorizontalVelocitiesMetersPerSecond[edgeIndex];
            const double upperDonor = upperMassRate >= 0.0 ? workspace.upperSpecificEnthalpies[edge.firstCellIndex]
                                                           : workspace.upperSpecificEnthalpies[edge.secondCellIndex];
            const double lowerDonor = upperMassRate >= 0.0 ? workspace.lowerSpecificEnthalpies[edge.secondCellIndex]
                                                           : workspace.lowerSpecificEnthalpies[edge.firstCellIndex];
            const double upperTransfer = upperMassRate * upperDonor * subcycleDeltaSeconds;
            const double lowerTransfer = (-upperMassRate) * lowerDonor * subcycleDeltaSeconds;
            workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= upperTransfer;
            workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += upperTransfer;
            workspace.lowerEnergyDeltasJoules[edge.firstCellIndex] -= lowerTransfer;
            workspace.lowerEnergyDeltasJoules[edge.secondCellIndex] += lowerTransfer;
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double verticalMassRate = upperMantleColumnMassKilogramsPerSquareMeter *
                                            workspace.netUpperOutflowFluxPerDepthSquareMetersPerSecond[cellIndex];
            const double verticalDonor = verticalMassRate >= 0.0 ? workspace.lowerSpecificEnthalpies[cellIndex]
                                                                 : workspace.upperSpecificEnthalpies[cellIndex];
            const double verticalTransfer = verticalMassRate * verticalDonor * subcycleDeltaSeconds;
            const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
            upperMantleEnthalpiesInOut[cellIndex] +=
                (workspace.upperEnergyDeltasJoules[cellIndex] + verticalTransfer) * inverseArea;
            lowerMantleEnthalpiesInOut[cellIndex] +=
                (workspace.lowerEnergyDeltasJoules[cellIndex] - verticalTransfer) * inverseArea;
        }
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
