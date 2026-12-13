#pragma once

#include "fault-history/fn/FaultHistory.hpp"
#include "magma-outlet/fn/MagmaOutlets.hpp"
#include "magma-transport/fn/TransportMagma.hpp"
#include "mantle-exchange/fn/MantleExchange.hpp"
#include "mantle-transport/fn/TransportMantle.hpp"
#include "planet/schema/PlanetState.hpp"
#include "plate-survey/fn/SurveyPlates.hpp"
#include "radiogenic/fn/RadiogenicEnergy.hpp"
#include "thermal-evolution/fn/ConductionLimit.hpp"
#include "thermal-exchange/fn/RadiateHeat.hpp"
#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] inline bool diffuse(SilicateColumnState& columns, std::span<const ThermalContact> contacts,
                                  double seconds, std::span<double> surfaceSpecificEnergy = {}) {
    auto& energy = columns.energyCounts;
    if (columns.meltingIntervals.empty() || energy.size() % columns.meltingIntervals.size() != 0 ||
        columns.massCounts.size() != energy.size() || columns.massKilograms.size() != energy.size() ||
        columns.temperatureKelvin.size() != energy.size() || columns.meltMassFraction.size() != energy.size()) {
        return false;
    }
    const auto width = energy.size() / columns.meltingIntervals.size();
    if (!surfaceSpecificEnergy.empty() && surfaceSpecificEnergy.size() != width) {
        return false;
    }
    auto& temperature = columns.temperatureKelvin;
    std::size_t index = 0;
    for (const auto& interval : columns.meltingIntervals) {
        for (const auto end = index + width; index < end; ++index) {
            // Round the ratio once. Separate projections start circulation in a uniform liquid shell.
            const double specificEnergy =
                world::specificEnergyJoulesPerKilogram(energy[index], columns.massCounts[index]);
            if (index >= energy.size() - surfaceSpecificEnergy.size()) {
                surfaceSpecificEnergy[index - (energy.size() - surfaceSpecificEnergy.size())] = specificEnergy;
            }
            const auto state = silicateThermalState(specificEnergy, interval);
            if (!state) {
                return false;
            }
            temperature[index] = state->temperatureKelvin;
            columns.meltMassFraction[index] = state->meltMassFraction;
        }
    }
    for (const auto& face : contacts) {
        const double first = temperature[face.first];
        const double second = temperature[face.second];
        if (!conductHeat(first + face.firstFraction * (temperature[face.firstSupport] - first),
                         second + face.secondFraction * (temperature[face.secondSupport] - second),
                         columns.conductivityWattsPerMeterKelvin * face.areaOverDistanceMeters, seconds,
                         energy[face.first], energy[face.second])) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool exchangeHeat(SilicateColumnState& columns, ThermalBudget& budget,
                                       const world::WorldGrid& grid, std::span<const double> incident,
                                       time::SimulationClock start, double seconds) {
    const double heating = radiogenicJoulesPerKilogram(start, seconds);
    const auto firstSurface = columns.energyCounts.size() - grid.totalCellCount;
    for (std::size_t index = 0; index < columns.energyCounts.size(); ++index) {
        const double mass = columns.massKilograms[index];
        auto& stock = columns.energyCounts[index];
        world::QuantityCount released{};
        if (!world::quantizeHeat(heating * mass, released) || !addThermalCounts(budget.radiogenic, released) ||
            __builtin_add_overflow(stock, released, &stock) || stock <= 0) {
            return false;
        }
        if (index >= firstSurface) {
            const auto cell = index - firstSurface;
            const double radiusRatio = 1. + columns.heightMeters[cell] / grid.planetRadiusMeters;
            const double areaSeconds = grid.cellAreasSquareMeters[cell] * radiusRatio * radiusRatio * seconds;
            // Black surface in vacuum. Absorptivity and emissivity are both one.
            world::QuantityCount absorbed{};
            world::QuantityCount emitted{};
            if (!world::quantizeHeat(incident[cell] * areaSeconds, absorbed) ||
                !addThermalCounts(budget.absorbed, absorbed) || __builtin_add_overflow(stock, absorbed, &stock) ||
                !radiateHeat(columns.massCounts[index], areaSeconds, stock, emitted) ||
                !addThermalCounts(budget.emitted, emitted)) {
                return false;
            }
            stock -= emitted;
        }
    }
    return true;
}

[[nodiscard]] inline bool advanceInterval(SilicateColumnState& columns, const PlanetState& confirmed,
                                          ThermalBudget& budget, std::span<const double> incident,
                                          time::SimulationClock start, double seconds, MantleFlow* flow,
                                          MantleWorkspace& workspace) {
    const auto& grid = *confirmed.grid;
    const auto& materials = *confirmed.materials;
    const auto& profile = *materials.hydrostaticProfile;
    const auto& previous = materials.mantleFlow;
    const auto reserved = workspace.magma.outlets.size();
    workspace.faults.openingSpecificEnergy.resize(grid.totalCellCount);
    if (!materials.network || !materials.contacts ||
        !prepareConduction(columns, workspace.magma, *materials.contacts, workspace.requiredJoulesPerKelvin) ||
        !diffuse(columns, *materials.contacts, seconds, workspace.faults.openingSpecificEnergy)) {
        return false;
    }
    const auto& network = *materials.network;
    const bool reuse = previous && time::areSimulationClocksEqual(start, previous->start);
    if (!reuse) {
        auto& responses = workspace.responses;
        if (!mantleResponses(columns, grid, profile, responses) ||
            !mixingConductances(columns, grid, profile, responses, workspace.faults.openingSpecificEnergy,
                                workspace.conductances)) {
            return false;
        }
        // Boussinesq. The density anomaly already entered the acceleration.
        // Keep the pressure and inertia references of the circulation solve.
        auto& forcing = workspace.forcing;
        forcing = responses;
        for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
            const auto& radii = grid.sphericalRadiiMeters;
            const auto sample = sampleHydrostaticProfile(profile, std::midpoint(radii[layer], radii[layer + 1]));
            if (!sample) {
                return false;
            }
            const auto end = (layer + 1) * grid.totalCellCount;
            for (auto index = layer * grid.totalCellCount; index < end; ++index) {
                forcing[index].densityKilogramsPerCubicMeter = sample->referenceDensityKilogramsPerCubicMeter;
            }
        }
        workspace.rates.resize((mantleLayers - 1) * network.edges.size());
        workspace.upperResistancePascalsPerVolumeRate.resize(network.edges.size());
        if (!mantleLoopRates(*network.circulation, forcing, workspace.rates,
                             workspace.upperResistancePascalsPerVolumeRate)) {
            return false;
        }
    }
    // Draw from the mixed state once. Thermal transfers never spend heat
    // already carried out on a material face. Only the final step is retained.
    workspace.faults.openingHeightsMeters = columns.heightMeters;
    if (flow) {
        flow->openingUnderthrusts = workspace.underthrusts;
        flow->openingMagma = workspace.magma;
    }
    if (!transferMixingHeat(columns, reuse ? *previous->conductanceWattsPerKelvin : workspace.conductances, seconds,
                            flow) ||
        !transportMantle(columns, materials, reuse ? *previous->responses : workspace.responses,
                         reuse ? *previous->loopRatesCubicMetersPerSecond : workspace.rates,
                         reuse ? *previous->upperResistancePascalsPerVolumeRate
                               : workspace.upperResistancePascalsPerVolumeRate,
                         seconds, workspace, flow) ||
        !applyMantleTransport(columns, materials, workspace, flow) ||
        !exchangeHeat(columns, budget, grid, incident, start, seconds) ||
        (!workspace.magma.outlets.empty() &&
         (!releaseMagmaOutlets(columns, workspace.magma, reserved, network.basalDensityKilogramsPerCubicMeter,
                               seconds) ||
          !restoreSurfaceColumns(materials, columns))) ||
        !evolveFaults(workspace.faults, grid, network, columns, workspace.faceMassCounts, start, seconds, flow,
                      workspace.magma.outlets) ||
        !transportMagma(materials, columns, start, seconds, workspace, flow, budget)) {
        return false;
    }
    // Producing even one drive fits every upper rate after settlement. The
    // counterflow correction changes energy alone. Faults use separate scratch.
    const bool settled = flow && flow->durationSeconds == seconds && !workspace.thrustDrives.empty();
    if (flow && !surveyPlates(grid, network, columns.heightMeters, workspace.plate, *flow, settled)) {
        return false;
    }
    if (flow && reuse) {
        flow->responses = previous->responses;
        flow->motions = previous->motions;
        flow->conductanceWattsPerKelvin = previous->conductanceWattsPerKelvin;
        flow->loopRatesCubicMetersPerSecond = previous->loopRatesCubicMetersPerSecond;
        flow->upperResistancePascalsPerVolumeRate = previous->upperResistancePascalsPerVolumeRate;
    } else if (flow) {
        auto motion = mantleCirculation(grid, workspace.forcing);
        if (!motion) {
            return false;
        }
        flow->responses = std::make_shared<const std::vector<MantleResponse>>(std::move(workspace.responses));
        flow->motions = std::make_shared<const std::vector<MantleMotion>>(std::move(*motion));
        flow->conductanceWattsPerKelvin =
            std::make_shared<const std::vector<double>>(std::move(workspace.conductances));
        flow->loopRatesCubicMetersPerSecond = std::make_shared<const std::vector<double>>(std::move(workspace.rates));
        flow->upperResistancePascalsPerVolumeRate =
            std::make_shared<const std::vector<double>>(std::move(workspace.upperResistancePascalsPerVolumeRate));
    }
    return true;
}

} // namespace derivean::simulation::planet
