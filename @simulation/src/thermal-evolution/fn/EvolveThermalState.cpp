// Cohesive implicit planetary thermal evolution driver (409 lines): couples conduction, conserved radiogenic
// decay, Earth-Moon tidal mantle dissipation, insolation, and radiative skin balance with exact ledger checks.
#include "thermal-evolution/fn/EvolveThermalState.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermal-evolution/fn/BuildConductanceNetwork.hpp"
#include "thermal-evolution/fn/ComputeCellThermalProperties.hpp"
#include "thermal-evolution/fn/ComputeContinentalThermalBlanketing.hpp"
#include "thermal-evolution/fn/ComputeRadiogenicHeating.hpp"
#include "thermal-evolution/fn/ComputeSurfaceInsolation.hpp"
#include "thermal-evolution/fn/EvaluateCellEnergyModel.hpp"
#include "thermal-evolution/fn/EvaluateMagmaOceanTransport.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvaluateThermalResidual.hpp"
#include "thermal-evolution/fn/SolveThermalSubstep.hpp"
#include "thermal-evolution/fn/ThermalCellDispatch.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "tidal-orbit/fn/EvaluateTidalDissipation.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace derivean::simulation::thermalEvolution {
namespace {

[[nodiscard]] double solveCellTemperatureFromCaloricTable(const CellCaloricTable& caloricTable, std::size_t cellIndex,
                                                          double targetEnergyJoules,
                                                          double initialTemperatureKelvin) noexcept {
    const double baseCapacity = caloricTable.baseHeatCapacityJoulesPerKelvin[cellIndex];
    const double maximumTemperature = caloricTable.maximumSupportedTemperatureKelvin[cellIndex];
    if (!(baseCapacity > 0.0) || !std::isfinite(baseCapacity)) {
        return std::clamp(initialTemperatureKelvin, 1.0e-3, maximumTemperature);
    }
    double totalLatentHeat = 0.0;
    const std::size_t bandBegin = caloricTable.bandOffsets[cellIndex];
    const std::size_t bandEnd = caloricTable.bandOffsets[cellIndex + 1U];
    for (std::size_t bandIndex = bandBegin; bandIndex < bandEnd; ++bandIndex) {
        totalLatentHeat += caloricTable.bands[bandIndex].latentHeatJoules;
    }
    double lowerBound = std::clamp((targetEnergyJoules - totalLatentHeat) / baseCapacity, 1.0e-3, maximumTemperature);
    double upperBound = std::clamp(targetEnergyJoules / baseCapacity, lowerBound, maximumTemperature);
    double temperature = std::clamp(initialTemperatureKelvin, lowerBound, upperBound);
    const double energyTolerance = 1.0e-14 * std::max(std::abs(targetEnergyJoules), 1.0);
    for (int iteration = 0; iteration < 32; ++iteration) {
        const auto [energyJoules, heatCapacity] =
            evaluateCellEnergyAndHeatCapacity(caloricTable, cellIndex, temperature);
        const double residual = energyJoules - targetEnergyJoules;
        if (std::abs(residual) <= energyTolerance ||
            (upperBound - lowerBound) <= 1.0e-14 * std::max(temperature, 1.0)) {
            break;
        }
        if (residual > 0.0) {
            upperBound = temperature;
        } else {
            lowerBound = temperature;
        }
        double nextTemperature = 0.5 * (lowerBound + upperBound);
        if (heatCapacity > 0.0 && std::isfinite(heatCapacity)) {
            const double newtonCandidate = temperature - residual / heatCapacity;
            if (newtonCandidate > lowerBound && newtonCandidate < upperBound) {
                nextTemperature = newtonCandidate;
            }
        }
        temperature = nextTemperature;
    }
    return temperature;
}

// Refreshes state-dependent pressures, caloric solidus/liquidus bands, temperatures, and surface-lid lockup
// temperatures from committed substep internal energies so internal substep boundaries match outer call boundaries.
void refreshSubstepThermalState(const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
                                const thermodynamics::ValidatedLawTable& validatedLaws,
                                std::span<const double> workingEnergiesJoules,
                                std::vector<double>& lastRefreshedEnergiesJoules, CellCaloricTable& caloricTable,
                                SurfaceLidModel& surfaceLidModel, std::vector<double>& pressuresPascals,
                                std::vector<double>& temperaturesKelvin, core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    const std::size_t radialLayerCount = static_cast<std::size_t>(fields.radialLayerCount);
    dispatchThermalCellRanges(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const bool isSurfaceCell =
                cellIndex > 0U && ((cellIndex - 1U) % radialLayerCount) == (radialLayerCount - 1U);
            const bool nearMeltingBand = isCellNearMeltingBand(caloricTable, cellIndex, temperaturesKelvin[cellIndex]);
            if (!isSurfaceCell && !nearMeltingBand) {
                continue;
            }
            const double currentEnergy = workingEnergiesJoules[cellIndex];
            const double previousEnergy = lastRefreshedEnergiesJoules[cellIndex];
            if (std::abs(currentEnergy - previousEnergy) <= 1.0e-7 * std::max(std::abs(previousEnergy), 1.0)) {
                continue;
            }
            lastRefreshedEnergiesJoules[cellIndex] = currentEnergy;
            const auto recoveredPressure = thermodynamics::recoverPressureFromVolumeAndEnergy(
                world::componentsAt(fields, cellIndex), validatedLaws, fields.volumeCubicMeters[cellIndex],
                currentEnergy);
            if (recoveredPressure && std::isfinite(*recoveredPressure)) {
                const double clampedPressure = std::max(0.0, *recoveredPressure);
                if (std::abs(clampedPressure - pressuresPascals[cellIndex]) > 1.0e4) {
                    pressuresPascals[cellIndex] = clampedPressure;
                    updateCellCaloricBandsForPressure(caloricTable, cellIndex, fields, clampedPressure, laws);
                    temperaturesKelvin[cellIndex] = solveCellTemperatureFromCaloricTable(
                        caloricTable, cellIndex, workingEnergiesJoules[cellIndex], temperaturesKelvin[cellIndex]);
                }
            }
            if (isSurfaceCell && surfaceLidModel.areaConductivitiesWattsMetersPerKelvin[cellIndex] > 0.0) {
                const double percolation = std::clamp(surfaceLidModel.meltPercolationThresholds[cellIndex], 0.0, 1.0);
                double weightedLockupKelvin = 0.0;
                const std::size_t bandBegin = caloricTable.bandOffsets[cellIndex];
                const std::size_t bandEnd = caloricTable.bandOffsets[cellIndex + 1U];
                for (std::size_t bandIndex = bandBegin; bandIndex < bandEnd; ++bandIndex) {
                    const auto& band = caloricTable.bands[bandIndex];
                    const double bandLockup =
                        band.solidusKelvin + percolation * std::max(0.0, band.liquidusKelvin - band.solidusKelvin);
                    weightedLockupKelvin += band.massFraction * bandLockup;
                }
                surfaceLidModel.lockupTemperaturesKelvin[cellIndex] = weightedLockupKelvin;
            }
        }
    });
}

} // namespace

ThermalStepConfiguration makeDefaultThermalStepConfiguration() noexcept {
    ThermalStepConfiguration configuration{};
    configuration.orbitConfiguration = astronomy::makeInitialOrbitConfiguration();
    return configuration;
}

std::expected<ThermalStepResult, std::string> evolveThermalState(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const ThermalStepConfiguration& configuration, std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Thermal evolution cancelled");
    }
    if (auto validConfiguration = validateThermalStepConfiguration(configuration); !validConfiguration) {
        return std::unexpected(std::move(validConfiguration.error()));
    }
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U || totalCells == 0U || initialStates.size() != totalCells ||
        fields.internalEnergyJoules.size() != totalCells) {
        return std::unexpected(
            "Thermal evolution requires consistent material fields and initial thermodynamic states");
    }
    const double intervalBeginSeconds = interval.beginSeconds.toDouble();
    const double totalDurationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(intervalBeginSeconds) || !std::isfinite(totalDurationSeconds) || !(totalDurationSeconds > 0.0)) {
        return std::unexpected("Thermal evolution requires a finite positive physical interval");
    }

    auto cellProperties = computeCellThermalProperties(fields, laws, workQueue);
    if (!cellProperties) {
        return std::unexpected(std::move(cellProperties.error()));
    }

    ConductanceNetwork network{};
    if (configuration.enableThermalConduction) {
        const std::vector<double> columnBlanketingMeters =
            configuration.enableSurfaceConductiveLid
                ? computeColumnContinentalBlanketingThicknessMeters(fields, laws, {}, workQueue)
                : std::vector<double>{};
        auto builtNetwork = buildConductanceNetwork(fields, *cellProperties, workQueue, columnBlanketingMeters);
        if (!builtNetwork) {
            return std::unexpected(std::move(builtNetwork.error()));
        }
        network = std::move(*builtNetwork);
        if (configuration.enableMagmaOceanConvectiveTransport) {
            populateMagmaOceanRadialInterfaces(fields, initialStates, laws, *cellProperties, network, workQueue);
        }
    } else {
        network.cellCount = totalCells;
        network.rowOffsets.assign(totalCells + 1U, 0U);
        network.diagonalConductanceSumsWattsPerKelvin.assign(totalCells, 0.0);
    }

    // Build radiative-conductive surface boundary-layer conductance parameters for every surface cell.
    SurfaceLidModel surfaceLidModel =
        buildSurfaceLidModel(fields, initialStates, laws, *cellProperties, configuration, workQueue);

    std::vector<double> solarPowersWatts(totalCells, 0.0);
    if (configuration.enableSolarInsolation) {
        auto computedSolar =
            computeSurfaceAbsorbedSolarPowersWatts(fields, *cellProperties, interval, configuration.orbitConfiguration);
        if (!computedSolar) {
            return std::unexpected(std::move(computedSolar.error()));
        }
        solarPowersWatts = std::move(*computedSolar);
    }

    std::vector<double> pressuresPascals(totalCells, 0.0);
    std::vector<double> temperaturesKelvin(totalCells, 0.0);
    std::vector<double> workingEnergiesJoules = fields.internalEnergyJoules;
    world::CompensatedSum initialEnergyTotal{};
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        pressuresPascals[cellIndex] = initialStates[cellIndex].pressurePascals;
        temperaturesKelvin[cellIndex] = initialStates[cellIndex].temperatureKelvin;
        if (!std::isfinite(workingEnergiesJoules[cellIndex]) || !(workingEnergiesJoules[cellIndex] > 0.0) ||
            !std::isfinite(temperaturesKelvin[cellIndex]) || !(temperaturesKelvin[cellIndex] > 0.0)) {
            return std::unexpected(
                std::format("Thermal evolution requires positive finite initial state at cell {}", cellIndex));
        }
        world::accumulate(initialEnergyTotal, workingEnergiesJoules[cellIndex]);
    }

    auto caloricTable = buildCellCaloricTable(fields, pressuresPascals, laws, workQueue);
    if (!caloricTable) {
        return std::unexpected(std::move(caloricTable.error()));
    }
    const auto validatedLaws = thermodynamics::validateComponentLaws(laws);

    ThermalSubstepWorkspace workspace{};
    std::vector<double> zeroCellVector(totalCells, 0.0);
    std::optional<CellRadiogenicModel> radiogenicModel;
    std::vector<double> instantaneousInternalSourcePowers(totalCells, 0.0);
    std::vector<double> substepRadiogenicEnergies(totalCells, 0.0);
    std::vector<double> substepInternalSourceEnergies(totalCells, 0.0);
    const double initialEpochAgeSeconds = std::max(0.0, configuration.orbitConfiguration.initialEpochAgeSeconds);
    const double geologicalIntervalBeginSeconds = initialEpochAgeSeconds + intervalBeginSeconds;
    if (configuration.enableRadiogenicHeating) {
        auto builtModel = buildCellRadiogenicModel(fields, laws, geologicalIntervalBeginSeconds, workQueue);
        if (!builtModel) {
            return std::unexpected(std::move(builtModel.error()));
        }
        radiogenicModel = std::move(*builtModel);
    }

    // Deposit real Earth-Moon tidal spin-orbit mechanical dissipation proportionally across interior silicate mantle
    // mass (Peale & Cassen 1978; Zahnle et al. 2015): radial tidal shear tractions vanish at the stress-free outer
    // radiating surface (r = R), so interior layers absorb tidal work (falling back to all silicate if 1 layer).
    std::vector<double> tidalMassWeights(totalCells, 0.0);
    bool hasTidalHeating = false;
    if (configuration.enableTidalHeating && configuration.orbitConfiguration.enableTidalSpinEvolution) {
        const bool excludeFreeSurfaceShell = fields.radialLayerCount >= 2U;
        const auto accumulateSilicateMassWeights = [&](bool skipSurface) noexcept {
            world::CompensatedSum totalSilicateMass{};
            for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
                if (skipSurface && cellIndex > 0U &&
                    ((cellIndex - 1U) % static_cast<std::size_t>(fields.radialLayerCount)) ==
                        static_cast<std::size_t>(fields.radialLayerCount - 1U)) {
                    tidalMassWeights[cellIndex] = 0.0;
                    continue;
                }
                double cellSilicateMass = 0.0;
                for (const auto& entry : world::componentsAt(fields, cellIndex)) {
                    if (!(entry.kilograms > 0.0)) {
                        continue;
                    }
                    const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
                    if (equation != nullptr &&
                        equation->conservedChemicalFamily == thermodynamics::silicateChemicalFamily) {
                        cellSilicateMass += entry.kilograms;
                    }
                }
                tidalMassWeights[cellIndex] = cellSilicateMass;
                world::accumulate(totalSilicateMass, cellSilicateMass);
            }
            return world::combined(totalSilicateMass);
        };
        double silicateTotal = accumulateSilicateMassWeights(excludeFreeSurfaceShell);
        if (!(silicateTotal > 0.0) && excludeFreeSurfaceShell) {
            silicateTotal = accumulateSilicateMassWeights(false);
        }
        if (silicateTotal > 0.0) {
            for (double& weight : tidalMassWeights) {
                weight /= silicateTotal;
            }
            hasTidalHeating = true;
        }
    }
    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);

    world::CompensatedSum totalSolarInput{};
    world::CompensatedSum totalRadiogenicInput{};
    world::CompensatedSum totalTidalInput{};
    world::CompensatedSum totalRadiatedOutput{};
    world::CompensatedSum totalConductionResidual{};
    world::CompensatedSum totalAlgebraicNetChange{};
    std::uint32_t substepCount = 0U;
    std::uint32_t totalNewtonIterations = 0U;
    std::uint32_t totalLinearIterations = 0U;
    double elapsedInStepSeconds = 0.0;

    std::vector<double> lastRefreshedEnergiesJoules = workingEnergiesJoules;
    while (substepCount < configuration.maximumAdaptiveSubsteps && elapsedInStepSeconds < totalDurationSeconds) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Thermal evolution cancelled");
        }
        if (substepCount > 0U && validatedLaws) {
            refreshSubstepThermalState(fields, laws, *validatedLaws, workingEnergiesJoules, lastRefreshedEnergiesJoules,
                                       *caloricTable, surfaceLidModel, pressuresPascals, temperaturesKelvin, workQueue);
        }
        const double remainingSeconds = totalDurationSeconds - elapsedInStepSeconds;
        const std::uint32_t substepsRemaining = configuration.maximumAdaptiveSubsteps - substepCount;
        const double substepStartGeologicalAgeSeconds = geologicalIntervalBeginSeconds + elapsedInStepSeconds;
        std::span<const double> internalPowersView{zeroCellVector};
        if (substepsRemaining > 1U && (radiogenicModel || hasTidalHeating)) {
            if (radiogenicModel) {
                evaluateRadiogenicPowersAtOffset(*radiogenicModel, elapsedInStepSeconds,
                                                 instantaneousInternalSourcePowers, workQueue);
            } else {
                std::ranges::fill(instantaneousInternalSourcePowers, 0.0);
            }
            if (hasTidalHeating) {
                const double probeDuration = std::min(remainingSeconds, 1.0);
                const double tidalPowerWatts =
                    astronomy::evaluateTidalDissipation(configuration.orbitConfiguration,
                                                        substepStartGeologicalAgeSeconds, probeDuration)
                        .meanDissipationPowerWatts;
                if (tidalPowerWatts > 0.0) {
                    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
                        instantaneousInternalSourcePowers[cellIndex] += tidalMassWeights[cellIndex] * tidalPowerWatts;
                    }
                }
            }
            internalPowersView = instantaneousInternalSourcePowers;
        }
        const double substepSeconds = computeAdaptiveSubstepSeconds(
            network, *caloricTable, surfaceLidModel, internalPowersView, solarPowersWatts, temperaturesKelvin,
            spaceTemperatureFourth, remainingSeconds, substepsRemaining,
            configuration.maximumRelativeTemperatureChangePerSubstep, workQueue);
        const bool isFinalSubstep = substepSeconds >= remainingSeconds;

        std::span<const double> internalEnergiesView{zeroCellVector};
        world::CompensatedSum substepRadiogenicSum{};
        world::CompensatedSum substepTidalSum{};
        if (radiogenicModel || hasTidalHeating) {
            if (radiogenicModel) {
                evaluateRadiogenicEnergiesOverSubstep(*radiogenicModel, elapsedInStepSeconds, substepSeconds,
                                                      substepRadiogenicEnergies, workQueue);
            } else {
                std::ranges::fill(substepRadiogenicEnergies, 0.0);
            }
            const double substepTidalTotalJoules =
                hasTidalHeating ? astronomy::evaluateTidalDissipation(configuration.orbitConfiguration,
                                                                      substepStartGeologicalAgeSeconds, substepSeconds)
                                      .dissipatedEnergyJoules
                                : 0.0;
            for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
                const double radiogenicEnergy = substepRadiogenicEnergies[cellIndex];
                const double tidalEnergy =
                    hasTidalHeating ? (tidalMassWeights[cellIndex] * substepTidalTotalJoules) : 0.0;
                substepInternalSourceEnergies[cellIndex] = radiogenicEnergy + tidalEnergy;
                world::accumulate(substepRadiogenicSum, radiogenicEnergy);
                world::accumulate(substepTidalSum, tidalEnergy);
            }
            internalEnergiesView = substepInternalSourceEnergies;
        }

        auto substepLedger =
            solveThermalSubstep(fields, laws, network, surfaceLidModel, internalEnergiesView, solarPowersWatts,
                                substepSeconds, configuration, *caloricTable, pressuresPascals, temperaturesKelvin,
                                workingEnergiesJoules, workspace, workQueue);
        if (!substepLedger) {
            return std::unexpected(std::move(substepLedger.error()));
        }
        world::accumulate(totalSolarInput, substepLedger->solarEnergyInputJoules);
        world::accumulate(totalRadiogenicInput, world::combined(substepRadiogenicSum));
        world::accumulate(totalTidalInput, world::combined(substepTidalSum));
        world::accumulate(totalRadiatedOutput, substepLedger->radiatedEnergyOutputJoules);
        world::accumulate(totalConductionResidual, substepLedger->internalConductionResidualJoules);
        world::accumulate(totalAlgebraicNetChange, substepLedger->algebraicNetEnergyChangeJoules);
        totalNewtonIterations += substepLedger->newtonIterations;
        totalLinearIterations += substepLedger->linearIterations;
        ++substepCount;
        if (isFinalSubstep) {
            break;
        }
        elapsedInStepSeconds += substepSeconds;
    }

    world::MaterialFields updatedFields = fields;
    updatedFields.internalEnergyJoules = std::move(workingEnergiesJoules);
    auto finalStates = thermodynamics::recoverMaterialStates(updatedFields, laws, workQueue, initialStates);
    if (!finalStates) {
        return std::unexpected(
            std::format("Thermal evolution final EOS recovery failed: {}", finalStates.error().materialError.reason));
    }

    auto ledger = verifyAndAssembleThermalLedger(
        fields.internalEnergyJoules, updatedFields.internalEnergyJoules, world::combined(initialEnergyTotal),
        world::combined(totalSolarInput), world::combined(totalRadiogenicInput), world::combined(totalTidalInput),
        world::combined(totalRadiatedOutput), world::combined(totalConductionResidual),
        world::combined(totalAlgebraicNetChange), configuration.energyBalanceRelativeTolerance, substepCount,
        totalNewtonIterations, totalLinearIterations);
    if (!ledger) {
        return std::unexpected(std::move(ledger.error()));
    }
    const SurfaceLidModel finalSurfaceLidModel =
        buildSurfaceLidModel(updatedFields, *finalStates, laws, *cellProperties, configuration, workQueue);
    const auto surfaceObservables = summarizeSurfaceLidObservables(updatedFields, *finalStates, finalSurfaceLidModel,
                                                                   solarPowersWatts, spaceTemperatureFourth, workQueue);
    ledger->meanSurfaceSkinTemperatureKelvin = surfaceObservables.meanSkinTemperatureKelvin;
    ledger->equatorSurfaceSkinTemperatureKelvin = surfaceObservables.equatorSkinTemperatureKelvin;
    ledger->poleSurfaceSkinTemperatureKelvin = surfaceObservables.poleSkinTemperatureKelvin;
    ledger->meanSurfaceConductiveHeatFluxWattsPerSquareMeter =
        surfaceObservables.meanConductiveHeatFluxWattsPerSquareMeter;
    return ThermalStepResult{std::move(updatedFields), std::move(*finalStates), *ledger};
}

std::expected<ThermalStepResult, std::string> evolveThermalState(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue) {
    return evolveThermalState(fields, initialStates, interval, thermodynamics::defaultComponentLaws(),
                              makeDefaultThermalStepConfiguration(), std::move(cancellation), workQueue);
}

} // namespace derivean::simulation::thermalEvolution
