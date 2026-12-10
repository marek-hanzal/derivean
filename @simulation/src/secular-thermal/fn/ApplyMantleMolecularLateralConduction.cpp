#include "secular-thermal/fn/ApplyMantleMolecularLateralConduction.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

bool applyConservativeMantleMolecularLateralConduction(
    const sphere::VoronoiSphereGrid& grid,
    double stepDeltaSeconds,
    double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter,
    std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut,
    std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut,
    MantleConvectionWorkspace& workspace
) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || grid.totalSurfaceAreaSquareMeters <= 0.0 ||
        workspace.preparedGridPointer != &grid ||
        !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds < 0.0 ||
        !std::isfinite(upperMantleColumnMassKilogramsPerSquareMeter) || upperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(lowerMantleColumnMassKilogramsPerSquareMeter) || lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        upperMantleEnthalpiesInOut.size() != cellCount ||
        lowerMantleEnthalpiesInOut.size() != cellCount ||
        upperMantleTemperaturesInOut.size() != cellCount ||
        lowerMantleTemperaturesInOut.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(upperMantleTemperaturesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleTemperaturesInOut[cellIndex])) {
            return false;
        }
    }
    if (stepDeltaSeconds == 0.0) {
        return true;
    }

    const double molecularLengthSquared = mantleMolecularThermalDiffusivitySquareMetersPerSecond * stepDeltaSeconds;
    const double molecularFourierNumber =
        molecularLengthSquared * workspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const double requiredSubcycles = molecularFourierNumber > 0.0
        ? (molecularFourierNumber / mantleConvectionMaximumCourantNumber)
        : 0.0;
    if (!std::isfinite(requiredSubcycles) ||
        requiredSubcycles > static_cast<double>(mantleMaximumAdvectionSubcycles)) {
        return false;
    }
    const std::size_t subcycleCount = requiredSubcycles > 0.0
        ? std::max<std::size_t>(1U, static_cast<std::size_t>(std::ceil(requiredSubcycles)))
        : 1U;
    const double subcycleLengthSquared = molecularLengthSquared / static_cast<double>(subcycleCount);

    const auto upperLayer = buildMantleLayerThermalParameters(upperMantleColumnMassKilogramsPerSquareMeter);
    const auto lowerLayer = buildMantleLayerThermalParameters(lowerMantleColumnMassKilogramsPerSquareMeter);

    // Effective lateral Fourier conductance: k_m * H_layer = kappa_mol * (m_layer * c_p).
    const double upperConductanceTimesStep = subcycleLengthSquared * upperLayer.sensibleHeatCapacityJoulesPerSquareMeterKelvin;
    const double lowerConductanceTimesStep = subcycleLengthSquared * lowerLayer.sensibleHeatCapacityJoulesPerSquareMeterKelvin;

    for (std::size_t subcycle = 0U; subcycle < subcycleCount; ++subcycle) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            upperMantleTemperaturesInOut[cellIndex] = invertMantleLayerTemperatureFastKelvin(
                upperMantleEnthalpiesInOut[cellIndex], upperLayer, upperMantleTemperaturesInOut[cellIndex]);
            lowerMantleTemperaturesInOut[cellIndex] = invertMantleLayerTemperatureFastKelvin(
                lowerMantleEnthalpiesInOut[cellIndex], lowerLayer, lowerMantleTemperaturesInOut[cellIndex]);
            workspace.upperEnergyDeltasJoules[cellIndex] = 0.0;
            workspace.lowerEnergyDeltasJoules[cellIndex] = 0.0;
        }
        for (const auto& edge : workspace.compactEdges) {
            const double upperFlux = upperConductanceTimesStep * edge.edgeGeometryRatio *
                (upperMantleTemperaturesInOut[edge.firstCellIndex] - upperMantleTemperaturesInOut[edge.secondCellIndex]);
            const double lowerFlux = lowerConductanceTimesStep * edge.edgeGeometryRatio *
                (lowerMantleTemperaturesInOut[edge.firstCellIndex] - lowerMantleTemperaturesInOut[edge.secondCellIndex]);
            workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= upperFlux;
            workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += upperFlux;
            workspace.lowerEnergyDeltasJoules[edge.firstCellIndex] -= lowerFlux;
            workspace.lowerEnergyDeltasJoules[edge.secondCellIndex] += lowerFlux;
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
            upperMantleEnthalpiesInOut[cellIndex] += workspace.upperEnergyDeltasJoules[cellIndex] * inverseArea;
            lowerMantleEnthalpiesInOut[cellIndex] += workspace.lowerEnergyDeltasJoules[cellIndex] * inverseArea;
        }
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
