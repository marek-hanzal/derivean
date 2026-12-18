#include "thermal-evolution/fn/RelaxStalledThermalCells.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "thermal-evolution/fn/EvaluateCellEnergyModel.hpp"
#include "thermal-evolution/fn/EvaluateMagmaOceanTransport.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/ThermalCellDispatch.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>

namespace derivean::simulation::thermalEvolution {
namespace {

struct ScalarCellResidual {
    double valueJoules = 0.0;
    double slopeJoulesPerKelvin = 0.0;
};

[[nodiscard]] ScalarCellResidual evaluateSingleCellEquation(
    const ConductanceNetwork& network, const CellCaloricTable& caloricTable, const SurfaceLidModel& surfaceLidModel,
    std::span<const double> trialTemperaturesKelvin, std::size_t cellIndex, double temperatureKelvin,
    double diagonalConductanceWattsPerKelvin, double solarPowerWatts, double substepSeconds,
    double spaceTemperatureFourth, double targetEnergyJoules) noexcept {
    const auto [energyJoules, heatCapacity] =
        evaluateCellEnergyAndHeatCapacity(caloricTable, cellIndex, temperatureKelvin);
    SurfaceLidBalance surfaceBalance{};
    double cellLiquidFraction = 0.0;
    double cellLiquidDerivative = 0.0;
    bool liquidEvaluated = false;
    const auto ensureLiquid = [&]() noexcept {
        if (!liquidEvaluated) {
            const auto [fraction, derivative] =
                evaluateCellLiquidFractionAndDerivative(caloricTable, cellIndex, temperatureKelvin);
            cellLiquidFraction = fraction;
            cellLiquidDerivative = derivative;
            liquidEvaluated = true;
        }
    };
    if (surfaceLidModel.radiationCoefficientsWattsPerKelvinFourth[cellIndex] > 0.0) {
        ensureLiquid();
        surfaceBalance = evaluateSurfaceLidBalance(surfaceLidModel, cellIndex, temperatureKelvin, cellLiquidFraction,
                                                   cellLiquidDerivative, solarPowerWatts, spaceTemperatureFourth);
    }

    double magmaOceanOutgoingWatts = 0.0;
    double magmaOceanSlopeWattsPerKelvin = 0.0;
    if (!network.magmaOceanRadialInterfaces.empty() && network.columnCount > 0U && network.radialLayerCount > 0U) {
        const std::size_t radialLayerCount = static_cast<std::size_t>(network.radialLayerCount);
        if (cellIndex == 0U) {
            ensureLiquid();
            for (std::uint32_t columnIndex = 0U; columnIndex < network.columnCount; ++columnIndex) {
                const auto& interfaceData =
                    network.magmaOceanRadialInterfaces[static_cast<std::size_t>(columnIndex) * radialLayerCount];
                if (!interfaceData.valid) {
                    continue;
                }
                const auto flux = evaluateMagmaOceanInterfaceFlux(interfaceData, temperatureKelvin, cellLiquidFraction,
                                                                  cellLiquidDerivative,
                                                                  trialTemperaturesKelvin[interfaceData.upperCellIndex]);
                magmaOceanOutgoingWatts += flux.upwardPowerWatts;
                magmaOceanSlopeWattsPerKelvin += flux.lowerTemperatureSlopeWattsPerKelvin;
            }
        } else {
            const std::size_t zeroBased = cellIndex - 1U;
            const std::size_t columnIndex = zeroBased / radialLayerCount;
            const std::size_t layerIndex = zeroBased % radialLayerCount;
            const std::size_t lowerSlot = columnIndex * radialLayerCount + layerIndex;
            if (lowerSlot < network.magmaOceanRadialInterfaces.size()) {
                const auto& lowerInterface = network.magmaOceanRadialInterfaces[lowerSlot];
                if (lowerInterface.valid) {
                    const double lowerTemperature = trialTemperaturesKelvin[lowerInterface.lowerCellIndex];
                    const auto [lowerLiquidFraction, lowerLiquidDerivative] = evaluateCellLiquidFractionAndDerivative(
                        caloricTable, lowerInterface.lowerCellIndex, lowerTemperature);
                    const auto flux = evaluateMagmaOceanInterfaceFlux(
                        lowerInterface, lowerTemperature, lowerLiquidFraction, lowerLiquidDerivative, temperatureKelvin);
                    magmaOceanOutgoingWatts -= flux.upwardPowerWatts;
                    magmaOceanSlopeWattsPerKelvin += flux.upperTemperatureSlopeWattsPerKelvin;
                }
            }
            if (layerIndex + 1U < radialLayerCount && lowerSlot + 1U < network.magmaOceanRadialInterfaces.size()) {
                const auto& upperInterface = network.magmaOceanRadialInterfaces[lowerSlot + 1U];
                if (upperInterface.valid) {
                    ensureLiquid();
                    const auto flux = evaluateMagmaOceanInterfaceFlux(
                        upperInterface, temperatureKelvin, cellLiquidFraction, cellLiquidDerivative,
                        trialTemperaturesKelvin[upperInterface.upperCellIndex]);
                    magmaOceanOutgoingWatts += flux.upwardPowerWatts;
                    magmaOceanSlopeWattsPerKelvin += flux.lowerTemperatureSlopeWattsPerKelvin;
                }
            }
        }
    }

    const double valueJoules = energyJoules +
                               substepSeconds * (surfaceBalance.emittedPowerWatts + magmaOceanOutgoingWatts) +
                               substepSeconds * diagonalConductanceWattsPerKelvin * temperatureKelvin -
                               targetEnergyJoules;
    const double slopeJoulesPerKelvin =
        heatCapacity +
        substepSeconds * (surfaceBalance.emittedPowerDerivativeWattsPerKelvin + magmaOceanSlopeWattsPerKelvin) +
        substepSeconds * diagonalConductanceWattsPerKelvin;
    return ScalarCellResidual{valueJoules, slopeJoulesPerKelvin};
}

} // namespace

bool relaxStalledThermalCells(const ConductanceNetwork& network, const CellCaloricTable& caloricTable,
                              const SurfaceLidModel& surfaceLidModel, std::span<const double> initialEnergiesJoules,
                              std::span<const double> radiogenicEnergiesJoules,
                              std::span<const double> solarPowersWatts, std::span<const double> cellEnergyScalesJoules,
                              std::span<const double> residualJoules, double substepSeconds,
                              double spaceTemperatureFourth, double minimumTemperatureFloorKelvin,
                              double residualThreshold, std::span<double> trialTemperaturesKelvin) noexcept {
    const std::size_t totalCells = network.cellCount;
    bool updatedAnyCell = false;

    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double cellScale = cellEnergyScalesJoules[cellIndex];
        if (std::abs(residualJoules[cellIndex]) <= residualThreshold * cellScale) {
            continue;
        }

        double neighborHeatingWatts = 0.0;
        const std::size_t begin = network.rowOffsets[cellIndex];
        const std::size_t end = network.rowOffsets[cellIndex + 1U];
        for (std::size_t entry = begin; entry < end; ++entry) {
            neighborHeatingWatts += network.neighborConductancesWattsPerKelvin[entry] *
                                    trialTemperaturesKelvin[network.neighborCells[entry]];
        }
        const double diagonalConductance = network.diagonalConductanceSumsWattsPerKelvin[cellIndex];
        const double solarPowerWatts = solarPowersWatts[cellIndex];
        const double targetEnergyJoules = initialEnergiesJoules[cellIndex] + radiogenicEnergiesJoules[cellIndex] +
                                          substepSeconds * (solarPowerWatts + neighborHeatingWatts);

        const double maximumAllowedTemperature = caloricTable.maximumSupportedTemperatureKelvin[cellIndex];
        double currentTemperature =
            std::clamp(trialTemperaturesKelvin[cellIndex], minimumTemperatureFloorKelvin, maximumAllowedTemperature);
        auto currentResidual = evaluateSingleCellEquation(network, caloricTable, surfaceLidModel,
                                                          trialTemperaturesKelvin, cellIndex, currentTemperature,
                                                          diagonalConductance, solarPowerWatts, substepSeconds,
                                                          spaceTemperatureFourth, targetEnergyJoules);
        const double absoluteTolerance = 1.0e-13 * cellScale;
        if (std::abs(currentResidual.valueJoules) <= absoluteTolerance) {
            continue;
        }

        double lowerBound = currentTemperature;
        double upperBound = currentTemperature;
        if (currentResidual.valueJoules > 0.0) {
            for (int expansion = 0; expansion < 48 && lowerBound > minimumTemperatureFloorKelvin; ++expansion) {
                lowerBound = std::max(minimumTemperatureFloorKelvin, 0.5 * lowerBound);
                const auto probe = evaluateSingleCellEquation(network, caloricTable, surfaceLidModel,
                                                              trialTemperaturesKelvin, cellIndex, lowerBound,
                                                              diagonalConductance, solarPowerWatts, substepSeconds,
                                                              spaceTemperatureFourth, targetEnergyJoules);
                if (probe.valueJoules <= 0.0) {
                    break;
                }
                upperBound = lowerBound;
            }
        } else {
            for (int expansion = 0; expansion < 48 && upperBound < maximumAllowedTemperature; ++expansion) {
                upperBound = std::min(maximumAllowedTemperature, std::max(2.0 * upperBound, upperBound + 200.0));
                const auto probe = evaluateSingleCellEquation(network, caloricTable, surfaceLidModel,
                                                              trialTemperaturesKelvin, cellIndex, upperBound,
                                                              diagonalConductance, solarPowerWatts, substepSeconds,
                                                              spaceTemperatureFourth, targetEnergyJoules);
                if (probe.valueJoules >= 0.0) {
                    break;
                }
                lowerBound = upperBound;
            }
        }

        currentTemperature = 0.5 * (lowerBound + upperBound);
        for (int iteration = 0; iteration < 56; ++iteration) {
            currentResidual = evaluateSingleCellEquation(network, caloricTable, surfaceLidModel,
                                                         trialTemperaturesKelvin, cellIndex, currentTemperature,
                                                         diagonalConductance, solarPowerWatts, substepSeconds,
                                                         spaceTemperatureFourth, targetEnergyJoules);
            if (std::abs(currentResidual.valueJoules) <= absoluteTolerance ||
                (upperBound - lowerBound) <= 1.0e-13 * std::max(currentTemperature, 1.0)) {
                break;
            }
            if (currentResidual.valueJoules > 0.0) {
                upperBound = currentTemperature;
            } else {
                lowerBound = currentTemperature;
            }
            double candidateTemperature = 0.5 * (lowerBound + upperBound);
            if (currentResidual.slopeJoulesPerKelvin > 0.0 && std::isfinite(currentResidual.slopeJoulesPerKelvin)) {
                const double newtonCandidate =
                    currentTemperature - (currentResidual.valueJoules / currentResidual.slopeJoulesPerKelvin);
                if (newtonCandidate > lowerBound && newtonCandidate < upperBound) {
                    candidateTemperature = newtonCandidate;
                }
            }
            currentTemperature = candidateTemperature;
        }

        trialTemperaturesKelvin[cellIndex] = currentTemperature;
        updatedAnyCell = true;
    }

    return updatedAnyCell;
}

bool refreshMeltingBandPressures(const world::MaterialFields& fields,
                                 std::span<const thermodynamics::ComponentLaw> laws,
                                 std::span<const double> previousTemperaturesKelvin,
                                 std::span<const double> solvedTemperaturesKelvin, CellCaloricTable& caloricTable,
                                 std::vector<double>& pressuresPascals, core::WorkQueue* workQueue) {
    const auto validatedLaws = thermodynamics::validateComponentLaws(laws);
    if (!validatedLaws) {
        return false;
    }
    const std::size_t totalCells = world::cellCount(fields);
    std::atomic<bool> updatedAnyPressure{false};
    dispatchThermalCellRanges(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) {
        bool localUpdated = false;
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double solvedTemperature = solvedTemperaturesKelvin[cellIndex];
            if (std::abs(solvedTemperature - previousTemperaturesKelvin[cellIndex]) <= 1.0 ||
                !isCellNearMeltingBand(caloricTable, cellIndex, solvedTemperature)) {
                continue;
            }
            const auto [trialEnergy, unusedCapacity] =
                evaluateCellEnergyAndHeatCapacity(caloricTable, cellIndex, solvedTemperature);
            const auto recoveredPressure = thermodynamics::recoverPressureFromVolumeAndEnergy(
                world::componentsAt(fields, cellIndex), *validatedLaws, fields.volumeCubicMeters[cellIndex],
                trialEnergy);
            if (!recoveredPressure) {
                continue;
            }
            if (std::abs(*recoveredPressure - pressuresPascals[cellIndex]) > 1.0e6) {
                pressuresPascals[cellIndex] = *recoveredPressure;
                updateCellCaloricBandsForPressure(caloricTable, cellIndex, fields, *recoveredPressure, laws);
                localUpdated = true;
            }
        }
        if (localUpdated) {
            updatedAnyPressure.store(true, std::memory_order_relaxed);
        }
    });
    return updatedAnyPressure.load(std::memory_order_relaxed);
}

} // namespace derivean::simulation::thermalEvolution
