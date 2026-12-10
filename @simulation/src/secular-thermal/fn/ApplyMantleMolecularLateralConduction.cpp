#include "secular-thermal/fn/ApplyMantleMolecularLateralConduction.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "secular-thermal/fn/ValidateDualLayerMantleFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

bool applyConservativeMantleMolecularLateralConduction(
    const sphere::VoronoiSphereGrid& grid, double stepDeltaSeconds, double upperMantleColumnMassKilogramsPerSquareMeter,
    double lowerMantleColumnMassKilogramsPerSquareMeter, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, std::span<double> upperMantleTemperaturesInOut,
    std::span<double> lowerMantleTemperaturesInOut, MantleConvectionWorkspace& workspace) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    if (grid.totalSurfaceAreaSquareMeters <= 0.0 || workspace.preparedGridPointer != &grid ||
        !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds < 0.0 ||
        !areDualLayerMantleFieldsValid(cellCount, upperMantleColumnMassKilogramsPerSquareMeter,
                                       lowerMantleColumnMassKilogramsPerSquareMeter, upperMantleEnthalpiesInOut,
                                       lowerMantleEnthalpiesInOut, upperMantleTemperaturesInOut,
                                       lowerMantleTemperaturesInOut)) {
        return false;
    }
    if (stepDeltaSeconds == 0.0) {
        return true;
    }

    const auto upperLayer = buildMantleLayerThermalParameters(upperMantleColumnMassKilogramsPerSquareMeter);
    const auto lowerLayer = buildMantleLayerThermalParameters(lowerMantleColumnMassKilogramsPerSquareMeter);

    // Physical lateral Fourier conductance through each spherical mantle shell: k_m * H_layer (W/K).
    // Stability uses each layer's true sensible diffusivity kappa_layer = (k_m * H_layer) / (m_layer * c_p)
    // (in mush dH/dT >= m_layer * c_p, so sensible heat capacity bounds the worst-case explicit Fourier number).
    const double upperLayerConductanceWattsPerKelvin =
        mantleThermalConductivityWattsPerMeterKelvin * upperMantleThicknessMeters;
    const double lowerLayerConductanceWattsPerKelvin =
        mantleThermalConductivityWattsPerMeterKelvin * lowerMantleThicknessMeters;
    const double maximumMolecularDiffusivitySquareMetersPerSecond =
        std::max(upperLayerConductanceWattsPerKelvin / upperLayer.sensibleHeatCapacityJoulesPerSquareMeterKelvin,
                 lowerLayerConductanceWattsPerKelvin / lowerLayer.sensibleHeatCapacityJoulesPerSquareMeterKelvin);

    const double molecularFourierNumber = maximumMolecularDiffusivitySquareMetersPerSecond * stepDeltaSeconds *
                                          workspace.maximumDiffusionGeometryFactorPerSquareMeter;
    if (!std::isfinite(molecularFourierNumber) || molecularFourierNumber < 0.0) {
        return false;
    }
    const double requiredSubcycles =
        molecularFourierNumber > 0.0 ? (molecularFourierNumber / mantleConvectionMaximumCourantNumber) : 0.0;
    if (!std::isfinite(requiredSubcycles) || requiredSubcycles > static_cast<double>(mantleMaximumAdvectionSubcycles)) {
        return false;
    }
    const std::size_t subcycleCount =
        requiredSubcycles > 0.0 ? std::max<std::size_t>(1U, static_cast<std::size_t>(std::ceil(requiredSubcycles)))
                                : 1U;
    const double subcycleDeltaSeconds = stepDeltaSeconds / static_cast<double>(subcycleCount);

    const double upperConductanceTimesStep = upperLayerConductanceWattsPerKelvin * subcycleDeltaSeconds;
    const double lowerConductanceTimesStep = lowerLayerConductanceWattsPerKelvin * subcycleDeltaSeconds;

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
                                     (upperMantleTemperaturesInOut[edge.firstCellIndex] -
                                      upperMantleTemperaturesInOut[edge.secondCellIndex]);
            const double lowerFlux = lowerConductanceTimesStep * edge.edgeGeometryRatio *
                                     (lowerMantleTemperaturesInOut[edge.firstCellIndex] -
                                      lowerMantleTemperaturesInOut[edge.secondCellIndex]);
            workspace.upperEnergyDeltasJoules[edge.firstCellIndex] -= upperFlux;
            workspace.upperEnergyDeltasJoules[edge.secondCellIndex] += upperFlux;
            workspace.lowerEnergyDeltasJoules[edge.firstCellIndex] -= lowerFlux;
            workspace.lowerEnergyDeltasJoules[edge.secondCellIndex] += lowerFlux;
        }
        applyDualLayerMantleEnergyDeltas(grid, workspace, upperMantleEnthalpiesInOut, lowerMantleEnthalpiesInOut);
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
