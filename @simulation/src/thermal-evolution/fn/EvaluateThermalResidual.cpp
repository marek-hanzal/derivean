// Cohesive implicit thermal residual, adaptive substepper & ledger evaluator (~425 lines): gathers pair conduction,
// radial magma-ocean transport, radiogenic sources, and radiative surface cooling with deterministic fixed-chunk
// reductions.
#include "thermal-evolution/fn/EvaluateThermalResidual.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <vector>

namespace derivean::simulation::thermalEvolution {
namespace {

constexpr std::size_t thermalResidualChunkSize = 1024U;
constexpr std::size_t inlineThermalChunkCapacity = 256U;
constexpr std::uint32_t magmaOceanFluxColumnChunkSize = 512U;

void evaluateAllMagmaOceanInterfaceFluxes(const ConductanceNetwork& network, const CellCaloricTable& caloricTable,
                                          std::span<const double> temperaturesKelvin,
                                          std::vector<MagmaOceanInterfaceFlux>& fluxesOut, core::WorkQueue* workQueue) {
    const std::size_t interfaceCount = network.magmaOceanRadialInterfaces.size();
    fluxesOut.resize(interfaceCount);
    if (interfaceCount == 0U || network.columnCount == 0U || network.radialLayerCount == 0U) {
        return;
    }
    const std::uint32_t columnCount = network.columnCount;
    const std::uint32_t radialLayerCount = network.radialLayerCount;
    const auto [centralCoreLiquidFraction, centralCoreLiquidDerivative] =
        evaluateCellLiquidFractionAndDerivative(caloricTable, 0U, temperaturesKelvin[0]);
    const double centralCoreTemperature = temperaturesKelvin[0];

    const auto evaluateColumnChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * magmaOceanFluxColumnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + magmaOceanFluxColumnChunkSize, columnCount));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t columnBase = static_cast<std::size_t>(columnIndex) * radialLayerCount;
            for (std::uint32_t upperLayer = 0U; upperLayer < radialLayerCount; ++upperLayer) {
                const std::size_t slot = columnBase + upperLayer;
                const auto& interfaceData = network.magmaOceanRadialInterfaces[slot];
                if (!interfaceData.valid) {
                    fluxesOut[slot] = {};
                    continue;
                }
                const double upperTemperature = temperaturesKelvin[interfaceData.upperCellIndex];
                if (upperLayer == 0U) {
                    if (!(interfaceData.adiabaticTemperatureRatio * centralCoreTemperature > upperTemperature)) {
                        fluxesOut[slot] = {};
                        continue;
                    }
                    fluxesOut[slot] = evaluateMagmaOceanInterfaceFlux(interfaceData, centralCoreTemperature,
                                                                      centralCoreLiquidFraction,
                                                                      centralCoreLiquidDerivative, upperTemperature);
                } else {
                    const double lowerTemperature = temperaturesKelvin[interfaceData.lowerCellIndex];
                    if (!(interfaceData.adiabaticTemperatureRatio * lowerTemperature > upperTemperature)) {
                        fluxesOut[slot] = {};
                        continue;
                    }
                    const auto [lowerLiquidFraction, lowerLiquidDerivative] = evaluateCellLiquidFractionAndDerivative(
                        caloricTable, interfaceData.lowerCellIndex, lowerTemperature);
                    fluxesOut[slot] = evaluateMagmaOceanInterfaceFlux(
                        interfaceData, lowerTemperature, lowerLiquidFraction, lowerLiquidDerivative, upperTemperature);
                }
            }
        }
    };

    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(columnCount) + magmaOceanFluxColumnChunkSize - 1U) /
                                      magmaOceanFluxColumnChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, evaluateColumnChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            evaluateColumnChunk(chunkIndex);
        }
    }
}

double accumulateCellMagmaOceanOutgoingWatts(const ConductanceNetwork& network,
                                             std::span<const MagmaOceanInterfaceFlux> magmaOceanFluxes,
                                             std::size_t cellIndex) noexcept {
    if (magmaOceanFluxes.empty() || network.columnCount == 0U || network.radialLayerCount == 0U) {
        return 0.0;
    }
    const std::size_t radialLayerCount = static_cast<std::size_t>(network.radialLayerCount);
    if (cellIndex == 0U) {
        world::CompensatedSum powerSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < network.columnCount; ++columnIndex) {
            const auto& flux = magmaOceanFluxes[static_cast<std::size_t>(columnIndex) * radialLayerCount];
            if (flux.upwardPowerWatts > 0.0) {
                world::accumulate(powerSum, flux.upwardPowerWatts);
            }
        }
        return world::combined(powerSum);
    }
    const std::size_t zeroBased = cellIndex - 1U;
    const std::size_t columnIndex = zeroBased / radialLayerCount;
    const std::size_t layerIndex = zeroBased % radialLayerCount;
    const std::size_t lowerSlot = columnIndex * radialLayerCount + layerIndex;
    double netOutgoingPowerWatts = 0.0;
    if (lowerSlot < magmaOceanFluxes.size()) {
        const auto& incomingFlux = magmaOceanFluxes[lowerSlot];
        if (incomingFlux.upwardPowerWatts > 0.0) {
            netOutgoingPowerWatts -= incomingFlux.upwardPowerWatts;
        }
    }
    if (layerIndex + 1U < radialLayerCount) {
        const std::size_t upperSlot = lowerSlot + 1U;
        if (upperSlot < magmaOceanFluxes.size()) {
            const auto& outgoingFlux = magmaOceanFluxes[upperSlot];
            if (outgoingFlux.upwardPowerWatts > 0.0) {
                netOutgoingPowerWatts += outgoingFlux.upwardPowerWatts;
            }
        }
    }
    return netOutgoingPowerWatts;
}

} // namespace

std::expected<void, std::string> validateThermalStepConfiguration(const ThermalStepConfiguration& configuration) {
    if (!std::isfinite(configuration.spaceTemperatureKelvin) || !(configuration.spaceTemperatureKelvin > 0.0)) {
        return std::unexpected("Thermal evolution requires a positive finite space temperature in K");
    }
    if (!std::isfinite(configuration.maximumRelativeTemperatureChangePerSubstep) ||
        !(configuration.maximumRelativeTemperatureChangePerSubstep > 0.0) ||
        configuration.maximumAdaptiveSubsteps == 0U) {
        return std::unexpected("Thermal evolution requires valid adaptive substep bounds");
    }
    if (!std::isfinite(configuration.newtonRelativeTolerance) || !(configuration.newtonRelativeTolerance > 0.0) ||
        configuration.maximumNewtonIterations == 0U ||
        !std::isfinite(configuration.conjugateGradientRelativeTolerance) ||
        !(configuration.conjugateGradientRelativeTolerance > 0.0) ||
        configuration.maximumConjugateGradientIterations == 0U ||
        !std::isfinite(configuration.energyBalanceRelativeTolerance) ||
        !(configuration.energyBalanceRelativeTolerance > 0.0)) {
        return std::unexpected("Thermal evolution requires positive finite solver and balance tolerances");
    }
    if (!std::isfinite(configuration.moltenConvectiveSkinMeters) || !(configuration.moltenConvectiveSkinMeters > 0.0)) {
        return std::unexpected("Thermal evolution requires positive finite surface boundary-layer skin scales");
    }
    return {};
}

ResidualEvaluation evaluateBackwardEulerResidual(
    const ConductanceNetwork& network, const CellCaloricTable& caloricTable, const SurfaceLidModel& surfaceLidModel,
    std::span<const double> initialEnergiesJoules, std::span<const double> radiogenicEnergiesJoules,
    std::span<const double> solarPowersWatts, std::span<const double> cellEnergyScalesJoules,
    std::span<const double> temperaturesKelvin, double substepSeconds, double spaceTemperatureFourth,
    std::vector<double>& residualOut, std::vector<double>* diagonalBaseOut, core::WorkQueue* workQueue,
    std::vector<MagmaOceanInterfaceFlux>* magmaOceanFluxesOut) {
    std::vector<MagmaOceanInterfaceFlux> localMagmaOceanFluxes;
    std::vector<MagmaOceanInterfaceFlux>& activeMagmaOceanFluxes =
        magmaOceanFluxesOut != nullptr ? *magmaOceanFluxesOut : localMagmaOceanFluxes;
    if (!network.magmaOceanRadialInterfaces.empty()) {
        evaluateAllMagmaOceanInterfaceFluxes(network, caloricTable, temperaturesKelvin, activeMagmaOceanFluxes,
                                             workQueue);
    } else {
        activeMagmaOceanFluxes.clear();
    }
    const std::span<const MagmaOceanInterfaceFlux> magmaOceanFluxView{activeMagmaOceanFluxes};

    const std::size_t totalCells = network.cellCount;
    const std::size_t chunkCount = (totalCells + thermalResidualChunkSize - 1U) / thermalResidualChunkSize;
    std::array<double, inlineThermalChunkCapacity> inlineMaximums{};
    std::array<double, inlineThermalChunkCapacity> inlineMeritSums{};
    std::vector<double> overflowMaximums;
    std::vector<double> overflowMeritSums;
    if (chunkCount > inlineThermalChunkCapacity) {
        overflowMaximums.assign(chunkCount, 0.0);
        overflowMeritSums.assign(chunkCount, 0.0);
    }
    const std::span<double> chunkMaximums = chunkCount <= inlineThermalChunkCapacity
                                                ? std::span{inlineMaximums.data(), chunkCount}
                                                : std::span{overflowMaximums};
    const std::span<double> chunkMeritSums = chunkCount <= inlineThermalChunkCapacity
                                                 ? std::span{inlineMeritSums.data(), chunkCount}
                                                 : std::span{overflowMeritSums};

    const auto evaluateChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t begin = chunkIndex * thermalResidualChunkSize;
        const std::size_t end = std::min(begin + thermalResidualChunkSize, totalCells);
        double localMaximum = 0.0;
        world::CompensatedSum localMerit{};
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const double temperature = temperaturesKelvin[cellIndex];
            const auto [equationOfStateEnergyJoules, heatCapacity] =
                evaluateCellEnergyAndHeatCapacity(caloricTable, cellIndex, temperature);
            const double solarPowerWatts = solarPowersWatts[cellIndex];
            const double solarEnergyJoules = substepSeconds * solarPowerWatts;
            SurfaceLidBalance surfaceBalance{};
            if (surfaceLidModel.radiationCoefficientsWattsPerKelvinFourth[cellIndex] > 0.0) {
                const auto [liquidFraction, liquidDerivative] =
                    evaluateCellLiquidFractionAndDerivative(caloricTable, cellIndex, temperature);
                surfaceBalance = evaluateSurfaceLidBalance(surfaceLidModel, cellIndex, temperature, liquidFraction,
                                                           liquidDerivative, solarPowerWatts, spaceTemperatureFourth);
            }
            const double emissionJoules = substepSeconds * surfaceBalance.emittedPowerWatts;

            double conductionPowerWatts = 0.0;
            const std::size_t rowBegin = network.rowOffsets[cellIndex];
            const std::size_t rowEnd = network.rowOffsets[cellIndex + 1U];
            for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                conductionPowerWatts += network.neighborConductancesWattsPerKelvin[entry] *
                                        (temperature - temperaturesKelvin[network.neighborCells[entry]]);
            }
            if (!magmaOceanFluxView.empty()) {
                conductionPowerWatts += accumulateCellMagmaOceanOutgoingWatts(network, magmaOceanFluxView, cellIndex);
            }

            const double residual = equationOfStateEnergyJoules - initialEnergiesJoules[cellIndex] -
                                    radiogenicEnergiesJoules[cellIndex] - solarEnergyJoules + emissionJoules +
                                    substepSeconds * conductionPowerWatts;
            residualOut[cellIndex] = residual;

            if (diagonalBaseOut != nullptr) {
                (*diagonalBaseOut)[cellIndex] =
                    heatCapacity + substepSeconds * surfaceBalance.emittedPowerDerivativeWattsPerKelvin;
            }

            const double scaled = residual / cellEnergyScalesJoules[cellIndex];
            localMaximum = std::max(localMaximum, std::abs(scaled));
            world::accumulate(localMerit, scaled * scaled);
        }
        chunkMaximums[chunkIndex] = localMaximum;
        chunkMeritSums[chunkIndex] = world::combined(localMerit);
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, evaluateChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            evaluateChunk(chunkIndex);
        }
    }

    double maximumScaledResidual = 0.0;
    world::CompensatedSum meritNormSquared{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        maximumScaledResidual = std::max(maximumScaledResidual, chunkMaximums[chunkIndex]);
        world::accumulate(meritNormSquared, chunkMeritSums[chunkIndex]);
    }
    return ResidualEvaluation{maximumScaledResidual, world::combined(meritNormSquared)};
}

double computeAdaptiveSubstepSeconds(const ConductanceNetwork& network, const CellCaloricTable& caloricTable,
                                     const SurfaceLidModel& surfaceLidModel,
                                     std::span<const double> radiogenicPowersWatts,
                                     std::span<const double> solarPowersWatts,
                                     std::span<const double> temperaturesKelvin, double spaceTemperatureFourth,
                                     double remainingSeconds, std::uint32_t substepsRemaining,
                                     double maximumRelativeTemperatureChange, core::WorkQueue* workQueue) {
    if (substepsRemaining <= 1U) {
        return remainingSeconds;
    }
    // Internal turbulent magma-ocean adiabatic equilibration is handled unconditionally stably by the exact implicit
    // Backward Euler radial Jacobian; size adaptive substeps strictly by physical radiative, conductive, and source
    // rates.
    const std::size_t totalCells = network.cellCount;
    const std::size_t chunkCount = (totalCells + thermalResidualChunkSize - 1U) / thermalResidualChunkSize;
    std::array<double, inlineThermalChunkCapacity> inlineMinimums{};
    std::vector<double> overflowMinimums;
    if (chunkCount > inlineThermalChunkCapacity) {
        overflowMinimums.assign(chunkCount, remainingSeconds);
    }
    const std::span<double> chunkMinimums = chunkCount <= inlineThermalChunkCapacity
                                                ? std::span{inlineMinimums.data(), chunkCount}
                                                : std::span{overflowMinimums};

    const auto probeChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t begin = chunkIndex * thermalResidualChunkSize;
        const std::size_t end = std::min(begin + thermalResidualChunkSize, totalCells);
        double localMinimum = remainingSeconds;
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const double temperature = temperaturesKelvin[cellIndex];
            const auto [unusedEnergy, heatCapacity] =
                evaluateCellEnergyAndHeatCapacity(caloricTable, cellIndex, temperature);
            const double solarPowerWatts = solarPowersWatts[cellIndex];
            double emittedWatts = 0.0;
            if (surfaceLidModel.radiationCoefficientsWattsPerKelvinFourth[cellIndex] > 0.0) {
                const auto [liquidFraction, liquidDerivative] =
                    evaluateCellLiquidFractionAndDerivative(caloricTable, cellIndex, temperature);
                emittedWatts = evaluateSurfaceLidBalance(surfaceLidModel, cellIndex, temperature, liquidFraction,
                                                         liquidDerivative, solarPowerWatts, spaceTemperatureFourth)
                                   .emittedPowerWatts;
            }
            double conductionWatts = 0.0;
            const std::size_t rowBegin = network.rowOffsets[cellIndex];
            const std::size_t rowEnd = network.rowOffsets[cellIndex + 1U];
            for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                conductionWatts += network.neighborConductancesWattsPerKelvin[entry] *
                                   (temperature - temperaturesKelvin[network.neighborCells[entry]]);
            }
            const double netPowerWatts =
                radiogenicPowersWatts[cellIndex] + solarPowerWatts - emittedWatts - conductionWatts;
            const double allowedDeltaKelvin = maximumRelativeTemperatureChange * std::max(temperature, 100.0);
            double effectiveHeatCapacity = heatCapacity;
            if (emittedWatts > 0.0 && !network.magmaOceanRadialInterfaces.empty() && cellIndex > 0U &&
                network.columnCount > 0U && network.radialLayerCount > 1U) {
                const std::size_t radialLayerCount = static_cast<std::size_t>(network.radialLayerCount);
                const std::size_t zeroBased = cellIndex - 1U;
                const std::size_t columnIndex = zeroBased / radialLayerCount;
                const std::size_t layerIndex = zeroBased % radialLayerCount;
                if (layerIndex + 1U == radialLayerCount) {
                    double chainCoupling = 1.0;
                    double accumulatedAdiabaticMarginKelvin = allowedDeltaKelvin;
                    for (std::size_t upperLayer = layerIndex; upperLayer > 0U; --upperLayer) {
                        const std::size_t slot = columnIndex * radialLayerCount + upperLayer;
                        if (slot >= network.magmaOceanRadialInterfaces.size()) {
                            break;
                        }
                        const auto& interfaceData = network.magmaOceanRadialInterfaces[slot];
                        if (!interfaceData.valid) {
                            break;
                        }
                        const double lowerTemperature = temperaturesKelvin[interfaceData.lowerCellIndex];
                        const double upperTemperature = temperaturesKelvin[interfaceData.upperCellIndex];
                        const double prospectiveExcessKelvin =
                            interfaceData.adiabaticTemperatureRatio * lowerTemperature -
                            (upperTemperature - accumulatedAdiabaticMarginKelvin);
                        if (!(prospectiveExcessKelvin > 0.0)) {
                            break;
                        }
                        const auto [lowerLiquidFraction, unusedDerivative] = evaluateCellLiquidFractionAndDerivative(
                            caloricTable, interfaceData.lowerCellIndex, lowerTemperature);
                        const double lowerMobility = rheology::computeSmoothFluidMobilityFactor(
                            lowerLiquidFraction, interfaceData.percolationThreshold);
                        chainCoupling *= lowerMobility;
                        if (chainCoupling < 1.0e-3) {
                            break;
                        }
                        const auto [unusedLowerEnergy, lowerHeatCapacity] = evaluateCellEnergyAndHeatCapacity(
                            caloricTable, interfaceData.lowerCellIndex, lowerTemperature);
                        effectiveHeatCapacity += chainCoupling * lowerHeatCapacity;
                        accumulatedAdiabaticMarginKelvin = std::min(
                            prospectiveExcessKelvin,
                            accumulatedAdiabaticMarginKelvin / std::max(interfaceData.adiabaticTemperatureRatio, 0.1));
                    }
                }
            }
            const double temperatureRateKelvinPerSecond = std::abs(netPowerWatts) / effectiveHeatCapacity;
            if (temperatureRateKelvinPerSecond > 1.0e-30) {
                localMinimum = std::min(localMinimum, allowedDeltaKelvin / temperatureRateKelvinPerSecond);
            }
        }
        chunkMinimums[chunkIndex] = localMinimum;
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, probeChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            probeChunk(chunkIndex);
        }
    }

    double characteristicSeconds = remainingSeconds;
    for (double value : chunkMinimums) {
        characteristicSeconds = std::min(characteristicSeconds, value);
    }

    const double exponent = std::min(static_cast<double>(substepsRemaining - 1U), 40.0);
    const double geometricFloorSeconds = remainingSeconds / std::pow(2.5, exponent);
    const double selectedSeconds = std::clamp(characteristicSeconds, geometricFloorSeconds, remainingSeconds);
    if (remainingSeconds - selectedSeconds <= 1.0e-9 * remainingSeconds) {
        return remainingSeconds;
    }
    return selectedSeconds;
}

std::expected<ThermalEnergyLedger, std::string> verifyAndAssembleThermalLedger(
    std::span<const double> initialEnergiesJoules, std::span<const double> finalEnergiesJoules,
    double initialEnergyTotal, double solarJoules, double radiogenicJoules, double tidalJoules, double radiatedJoules,
    double conductionResidualJoules, double algebraicNetChange, double relativeTolerance, std::uint32_t substepCount,
    std::uint32_t totalNewtonIterations, std::uint32_t totalLinearIterations) {
    world::CompensatedSum finalEnergyTotal{};
    world::CompensatedSum committedNetChange{};
    world::CompensatedSum energyMagnitudeSum{};
    for (std::size_t cellIndex = 0U; cellIndex < initialEnergiesJoules.size(); ++cellIndex) {
        const double beforeEnergy = initialEnergiesJoules[cellIndex];
        const double afterEnergy = finalEnergiesJoules[cellIndex];
        world::accumulate(finalEnergyTotal, afterEnergy);
        world::accumulate(committedNetChange, afterEnergy - beforeEnergy);
        world::accumulate(energyMagnitudeSum, std::max(std::abs(beforeEnergy), std::abs(afterEnergy)));
    }

    const double expectedNetChange = solarJoules + radiogenicJoules + tidalJoules - radiatedJoules;
    const double actualNetChange = world::combined(committedNetChange);
    const double algebraicResidual = algebraicNetChange - expectedNetChange;
    const double balanceResidual = actualNetChange - expectedNetChange;

    const double fluxScale = std::max(
        {std::abs(algebraicNetChange), std::abs(expectedNetChange),
         std::abs(solarJoules) + std::abs(radiogenicJoules) + std::abs(tidalJoules) + std::abs(radiatedJoules), 1.0});
    const double algebraicTolerance = relativeTolerance * fluxScale + 1.0e-12;
    const double committedTolerance =
        relativeTolerance * std::max(fluxScale, std::abs(actualNetChange)) +
        64.0 * std::numeric_limits<double>::epsilon() * world::combined(energyMagnitudeSum);
    if (!std::isfinite(algebraicResidual) || std::abs(algebraicResidual) > algebraicTolerance ||
        !std::isfinite(balanceResidual) || std::abs(balanceResidual) > committedTolerance) {
        return std::unexpected(std::format(
            "Thermal evolution violated energy conservation (algebraic residual {:.3e} J, committed residual {:.3e} J)",
            algebraicResidual, balanceResidual));
    }

    return ThermalEnergyLedger{
        .initialTotalInternalEnergyJoules = initialEnergyTotal,
        .finalTotalInternalEnergyJoules = world::combined(finalEnergyTotal),
        .solarEnergyInputJoules = solarJoules,
        .radiogenicEnergyInputJoules = radiogenicJoules,
        .tidalEnergyInputJoules = tidalJoules,
        .radiatedEnergyOutputJoules = radiatedJoules,
        .internalConductionResidualJoules = conductionResidualJoules,
        .netInternalEnergyChangeJoules = actualNetChange,
        .algebraicFluxResidualJoules = algebraicResidual,
        .balanceResidualJoules = balanceResidual,
        .substepCount = substepCount,
        .totalNewtonIterations = totalNewtonIterations,
        .totalLinearIterations = totalLinearIterations,
    };
}

} // namespace derivean::simulation::thermalEvolution
