#include "thermal-evolution/fn/EvolveThermalState.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermal-evolution/fn/BuildConductanceNetwork.hpp"
#include "thermal-evolution/fn/ComputeCellThermalProperties.hpp"
#include "thermal-evolution/fn/ComputeRadiogenicHeating.hpp"
#include "thermal-evolution/fn/ComputeSurfaceInsolation.hpp"
#include "thermal-evolution/fn/EvaluateCellEnergyModel.hpp"
#include "thermal-evolution/fn/EvaluateThermalResidual.hpp"
#include "thermal-evolution/fn/SolveThermalSubstep.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::simulation::thermalEvolution {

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

    auto cellProperties = computeCellThermalProperties(fields, laws);
    if (!cellProperties) {
        return std::unexpected(std::move(cellProperties.error()));
    }

    ConductanceNetwork network{};
    if (configuration.enableThermalConduction) {
        auto builtNetwork = buildConductanceNetwork(fields, *cellProperties);
        if (!builtNetwork) {
            return std::unexpected(std::move(builtNetwork.error()));
        }
        network = std::move(*builtNetwork);
    } else {
        network.cellCount = totalCells;
        network.rowOffsets.assign(totalCells + 1U, 0U);
        network.diagonalConductanceSumsWattsPerKelvin.assign(totalCells, 0.0);
    }

    // On the smooth convex Phase-1 sphere, planet-to-planet self-view factor is identically 0;
    // every surface cell radiates freely to space at spaceTemperatureKelvin.
    std::vector<double> surfaceRadiationCoefficients(totalCells, 0.0);
    if (configuration.enableSurfaceRadiation) {
        const auto& grid = *fields.grid;
        for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount; ++columnIndex) {
            const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
            const double surfaceArea = world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex],
                                                                         fields.outerRadiusMeters[surfaceCell]);
            surfaceRadiationCoefficients[surfaceCell] =
                (*cellProperties)[surfaceCell].surfaceThermalEmissivity *
                material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * surfaceArea;
        }
    }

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

    auto caloricTable = buildCellCaloricTable(fields, pressuresPascals, laws);
    if (!caloricTable) {
        return std::unexpected(std::move(caloricTable.error()));
    }

    ThermalSubstepWorkspace workspace{};
    std::vector<double> substepSolarEnergies(totalCells, 0.0);
    std::vector<double> zeroCellVector(totalCells, 0.0);
    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);

    world::CompensatedSum totalSolarInput{};
    world::CompensatedSum totalRadiogenicInput{};
    world::CompensatedSum totalRadiatedOutput{};
    world::CompensatedSum totalConductionResidual{};
    world::CompensatedSum totalAlgebraicNetChange{};
    std::uint32_t substepCount = 0U;
    std::uint32_t totalNewtonIterations = 0U;
    std::uint32_t totalLinearIterations = 0U;
    double elapsedInStepSeconds = 0.0;

    while (substepCount < configuration.maximumAdaptiveSubsteps && elapsedInStepSeconds < totalDurationSeconds) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Thermal evolution cancelled");
        }
        const double remainingSeconds = totalDurationSeconds - elapsedInStepSeconds;
        const std::uint32_t substepsRemaining = configuration.maximumAdaptiveSubsteps - substepCount;
        std::vector<double> instantaneousRadiogenicPowers;
        if (substepsRemaining > 1U && configuration.enableRadiogenicHeating) {
            auto computedPowers =
                computeCellRadiogenicPowersWatts(fields, laws, intervalBeginSeconds + elapsedInStepSeconds);
            if (!computedPowers) {
                return std::unexpected(std::move(computedPowers.error()));
            }
            instantaneousRadiogenicPowers = std::move(*computedPowers);
        }
        const std::span<const double> radiogenicPowersView =
            instantaneousRadiogenicPowers.empty() ? std::span<const double>{zeroCellVector}
                                                  : std::span<const double>{instantaneousRadiogenicPowers};
        const double substepSeconds = computeAdaptiveSubstepSeconds(
            network, *caloricTable, surfaceRadiationCoefficients, radiogenicPowersView, solarPowersWatts,
            temperaturesKelvin, spaceTemperatureFourth, remainingSeconds, substepsRemaining,
            configuration.maximumRelativeTemperatureChangePerSubstep);
        const bool isFinalSubstep = substepSeconds >= remainingSeconds;

        std::vector<double> substepRadiogenicEnergies;
        if (configuration.enableRadiogenicHeating) {
            auto computedRadiogenic = computeCellRadiogenicEnergiesJoules(
                fields, laws, intervalBeginSeconds + elapsedInStepSeconds, substepSeconds);
            if (!computedRadiogenic) {
                return std::unexpected(std::move(computedRadiogenic.error()));
            }
            substepRadiogenicEnergies = std::move(*computedRadiogenic);
        }
        const std::span<const double> radiogenicEnergiesView = substepRadiogenicEnergies.empty()
                                                                   ? std::span<const double>{zeroCellVector}
                                                                   : std::span<const double>{substepRadiogenicEnergies};
        for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
            substepSolarEnergies[cellIndex] = substepSeconds * solarPowersWatts[cellIndex];
        }

        auto substepLedger =
            solveThermalSubstep(fields, laws, network, surfaceRadiationCoefficients, radiogenicEnergiesView,
                                substepSolarEnergies, substepSeconds, configuration, *caloricTable, pressuresPascals,
                                temperaturesKelvin, workingEnergiesJoules, workspace);
        if (!substepLedger) {
            return std::unexpected(std::move(substepLedger.error()));
        }
        world::accumulate(totalSolarInput, substepLedger->solarEnergyInputJoules);
        world::accumulate(totalRadiogenicInput, substepLedger->radiogenicEnergyInputJoules);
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
    auto finalStates = thermodynamics::recoverMaterialStates(updatedFields, laws, workQueue);
    if (!finalStates) {
        return std::unexpected(
            std::format("Thermal evolution final EOS recovery failed: {}", finalStates.error().materialError.reason));
    }

    auto ledger = verifyAndAssembleThermalLedger(
        fields.internalEnergyJoules, updatedFields.internalEnergyJoules, world::combined(initialEnergyTotal),
        world::combined(totalSolarInput), world::combined(totalRadiogenicInput), world::combined(totalRadiatedOutput),
        world::combined(totalConductionResidual), world::combined(totalAlgebraicNetChange),
        configuration.energyBalanceRelativeTolerance, substepCount, totalNewtonIterations, totalLinearIterations);
    if (!ledger) {
        return std::unexpected(std::move(ledger.error()));
    }
    return ThermalStepResult{std::move(updatedFields), std::move(*finalStates), *ledger};
}

std::expected<ThermalStepResult, std::string> evolveThermalState(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue) {
    return evolveThermalState(fields, initialStates, interval, thermodynamics::defaultComponentLaws(),
                              makeDefaultThermalStepConfiguration(), std::move(cancellation), workQueue);
}

} // namespace derivean::simulation::thermalEvolution
