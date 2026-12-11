#include "secular-thermal/fn/ApplyMantleUpwindAdvection.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/ValidateDualLayerMantleFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] double computeMaximumAdvectionOutflowRatePerSecond(
    const sphere::VoronoiSphereGrid& grid, const std::vector<CompactConvectionEdge>& compactEdges,
    std::span<const double> edgeVelocities, std::span<const double> upperMantleColumnMasses,
    double lowerMantleColumnMass, std::vector<double>& cellUpperOutflowMassRateKilogramsPerSecond,
    std::vector<double>& cellLowerOutflowMassRateKilogramsPerSecond,
    std::vector<double>& netUpperDivergenceMassRateKilogramsPerSecond) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = compactEdges.size();

    std::fill(cellUpperOutflowMassRateKilogramsPerSecond.begin(), cellUpperOutflowMassRateKilogramsPerSecond.end(),
              0.0);
    std::fill(cellLowerOutflowMassRateKilogramsPerSecond.begin(), cellLowerOutflowMassRateKilogramsPerSecond.end(),
              0.0);
    std::fill(netUpperDivergenceMassRateKilogramsPerSecond.begin(), netUpperDivergenceMassRateKilogramsPerSecond.end(),
              0.0);

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = compactEdges[edgeIndex];
        const double edgeUpperMass =
            0.5 * (upperMantleColumnMasses[edge.firstCellIndex] + upperMantleColumnMasses[edge.secondCellIndex]);
        const double upperMassRate = edgeUpperMass * edge.edgeLengthMeters * edgeVelocities[edgeIndex];
        netUpperDivergenceMassRateKilogramsPerSecond[edge.firstCellIndex] += upperMassRate;
        netUpperDivergenceMassRateKilogramsPerSecond[edge.secondCellIndex] -= upperMassRate;
        if (upperMassRate >= 0.0) {
            cellUpperOutflowMassRateKilogramsPerSecond[edge.firstCellIndex] += upperMassRate;
            cellLowerOutflowMassRateKilogramsPerSecond[edge.secondCellIndex] += upperMassRate;
        } else {
            const double magnitude = -upperMassRate;
            cellUpperOutflowMassRateKilogramsPerSecond[edge.secondCellIndex] += magnitude;
            cellLowerOutflowMassRateKilogramsPerSecond[edge.firstCellIndex] += magnitude;
        }
    }

    double maximumOutflowRatePerSecond = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double verticalMassRate = netUpperDivergenceMassRateKilogramsPerSecond[cellIndex];
        if (verticalMassRate > 0.0) {
            cellLowerOutflowMassRateKilogramsPerSecond[cellIndex] += verticalMassRate;
        } else if (verticalMassRate < 0.0) {
            cellUpperOutflowMassRateKilogramsPerSecond[cellIndex] += -verticalMassRate;
        }
        const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
        const double upperRate =
            cellUpperOutflowMassRateKilogramsPerSecond[cellIndex] * inverseArea / upperMantleColumnMasses[cellIndex];
        const double lowerRate =
            cellLowerOutflowMassRateKilogramsPerSecond[cellIndex] * inverseArea / lowerMantleColumnMass;
        maximumOutflowRatePerSecond = std::max({maximumOutflowRatePerSecond, upperRate, lowerRate});
    }
    return maximumOutflowRatePerSecond;
}

} // namespace

bool applyConservativeMantleUpwindAdvection(
    const sphere::VoronoiSphereGrid& grid, double stepDeltaSeconds, std::span<const double> upperMantleColumnMasses,
    double lowerMantleColumnMassKilogramsPerSquareMeter, std::span<const double> startConvectionPotentialsPascals,
    std::span<const double> startDynamicViscositiesPascalSeconds, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut, std::span<double> lowerMantleRadiogenicMassesInOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = workspace.compactEdges.size();
    bool advectRadiogenic = false;
    if (cellCount == 0U || workspace.preparedGridPointer != &grid || workspace.preparedCellCount != cellCount ||
        workspace.preparedEdgeCount != grid.edges.size() || !std::isfinite(stepDeltaSeconds) ||
        stepDeltaSeconds <= 0.0 || upperMantleColumnMasses.size() != cellCount ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) ||
        lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 || startConvectionPotentialsPascals.size() != cellCount ||
        startDynamicViscositiesPascalSeconds.size() != cellCount || upperMantleEnthalpiesInOut.size() != cellCount ||
        lowerMantleEnthalpiesInOut.size() != cellCount ||
        !areOptionalRadiogenicSpansValid(cellCount, upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut,
                                         advectRadiogenic)) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleColumnMasses[cellIndex]) || upperMantleColumnMasses[cellIndex] <= 0.0 ||
            !std::isfinite(startConvectionPotentialsPascals[cellIndex]) ||
            !std::isfinite(startDynamicViscositiesPascalSeconds[cellIndex]) ||
            startDynamicViscositiesPascalSeconds[cellIndex] <= 0.0 ||
            !std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex])) {
            return false;
        }
    }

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
        grid, workspace.compactEdges, workspace.edgeHorizontalVelocitiesMetersPerSecond, upperMantleColumnMasses,
        lowerMantleColumnMassKilogramsPerSquareMeter, workspace.cellUpperOutflowMassRateKilogramsPerSecond,
        workspace.cellLowerOutflowMassRateKilogramsPerSecond, workspace.netUpperDivergenceMassRateKilogramsPerSecond);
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
            const double inverseUpperColumnMass = 1.0 / upperMantleColumnMasses[cellIndex];
            workspace.upperSpecificEnthalpies[cellIndex] =
                upperMantleEnthalpiesInOut[cellIndex] * inverseUpperColumnMass;
            workspace.lowerSpecificEnthalpies[cellIndex] =
                lowerMantleEnthalpiesInOut[cellIndex] * inverseLowerColumnMass;
            workspace.upperEnergyDeltasJoules[cellIndex] = 0.0;
            workspace.lowerEnergyDeltasJoules[cellIndex] = 0.0;
            if (advectRadiogenic) {
                workspace.upperSpecificRadiogenic[cellIndex] =
                    upperMantleRadiogenicMassesInOut[cellIndex] * inverseUpperColumnMass;
                workspace.lowerSpecificRadiogenic[cellIndex] =
                    lowerMantleRadiogenicMassesInOut[cellIndex] * inverseLowerColumnMass;
                workspace.upperRadiogenicDeltasKilograms[cellIndex] = 0.0;
                workspace.lowerRadiogenicDeltasKilograms[cellIndex] = 0.0;
            }
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = workspace.compactEdges[edgeIndex];
            const double edgeUpperMass =
                0.5 * (upperMantleColumnMasses[edge.firstCellIndex] + upperMantleColumnMasses[edge.secondCellIndex]);
            const double upperMassMoved = edgeUpperMass * edge.edgeLengthMeters *
                                          workspace.edgeHorizontalVelocitiesMetersPerSecond[edgeIndex] *
                                          subcycleDeltaSeconds;
            const std::uint32_t upperDonorIndex = upperMassMoved >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            const std::uint32_t lowerDonorIndex = upperMassMoved >= 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
            const double upperTransfer = upperMassMoved * workspace.upperSpecificEnthalpies[upperDonorIndex];
            const double lowerTransfer = (-upperMassMoved) * workspace.lowerSpecificEnthalpies[lowerDonorIndex];
            workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= upperTransfer;
            workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += upperTransfer;
            workspace.lowerEnergyDeltasJoules[edge.firstCellIndex] -= lowerTransfer;
            workspace.lowerEnergyDeltasJoules[edge.secondCellIndex] += lowerTransfer;
            if (advectRadiogenic) {
                const double upperRadiogenic = upperMassMoved * workspace.upperSpecificRadiogenic[upperDonorIndex];
                const double lowerRadiogenic = (-upperMassMoved) * workspace.lowerSpecificRadiogenic[lowerDonorIndex];
                workspace.upperRadiogenicDeltasKilograms[edge.firstCellIndex] -= upperRadiogenic;
                workspace.upperRadiogenicDeltasKilograms[edge.secondCellIndex] += upperRadiogenic;
                workspace.lowerRadiogenicDeltasKilograms[edge.firstCellIndex] -= lowerRadiogenic;
                workspace.lowerRadiogenicDeltasKilograms[edge.secondCellIndex] += lowerRadiogenic;
            }
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double verticalMassMoved =
                workspace.netUpperDivergenceMassRateKilogramsPerSecond[cellIndex] * subcycleDeltaSeconds;
            const double verticalDonorEnthalpy = verticalMassMoved >= 0.0
                                                     ? workspace.lowerSpecificEnthalpies[cellIndex]
                                                     : workspace.upperSpecificEnthalpies[cellIndex];
            const double verticalTransfer = verticalMassMoved * verticalDonorEnthalpy;
            const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
            upperMantleEnthalpiesInOut[cellIndex] +=
                (workspace.upperEnergyDeltasJoules[cellIndex] + verticalTransfer) * inverseArea;
            lowerMantleEnthalpiesInOut[cellIndex] +=
                (workspace.lowerEnergyDeltasJoules[cellIndex] - verticalTransfer) * inverseArea;
            if (advectRadiogenic) {
                const double verticalDonorRadiogenic = verticalMassMoved >= 0.0
                                                           ? workspace.lowerSpecificRadiogenic[cellIndex]
                                                           : workspace.upperSpecificRadiogenic[cellIndex];
                const double verticalRadiogenic = verticalMassMoved * verticalDonorRadiogenic;
                upperMantleRadiogenicMassesInOut[cellIndex] +=
                    (workspace.upperRadiogenicDeltasKilograms[cellIndex] + verticalRadiogenic) * inverseArea;
                lowerMantleRadiogenicMassesInOut[cellIndex] +=
                    (workspace.lowerRadiogenicDeltasKilograms[cellIndex] - verticalRadiogenic) * inverseArea;
            }
        }
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
