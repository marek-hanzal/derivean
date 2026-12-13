#pragma once

#include "insolation-mean/fn/MeanSunlight.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-archive/fn/Encoding.hpp"

#include <algorithm>
#include <span>

namespace derivean::simulation::planet {

[[nodiscard]] inline bool restoreClosedSurface(const PlanetMaterials& materials, SilicateColumnState& columns,
                                               std::span<const world::QuantityCount> input, bool initial) {
    if (!materials.network || input.size() != materials.inventory->grid->totalCellCount ||
        columns.massCounts.size() < input.size() ||
        (initial && !std::ranges::equal(input, materials.network->referenceSurfaceMassCounts))) {
        return false;
    }
    // The committed endpoint already balances against assembly. Require
    // this interval to preserve that total down to the last mass count.
    auto surface = std::span(columns.massCounts).last(input.size());
    world::QuantityCount change{};
    for (std::size_t cell = 0; cell < input.size(); ++cell) {
        if (input[cell] <= 0 || __builtin_add_overflow(change, input[cell] - surface[cell], &change)) {
            return false;
        }
        surface[cell] = input[cell];
    }
    return change == 0 && restoreSurfaceColumns(materials, columns);
}

// Re-evaluate one interval from its physical inputs. Never deserialize
// velocities, transfer rates or other redundant, potentially stale fields.
[[nodiscard]] inline std::shared_ptr<const MantleFlow> recoverFlow(
    const PlanetState& state, time::SimulationClock start, std::vector<world::QuantityCount> input,
    std::vector<world::QuantityCount> surfaceMass, ThermalBudget inputBudget, const FaultState* openingFaults,
    std::shared_ptr<const FaultSurvey>& survey) {
    using world::archive::require;
    require(validCumulativeHeat(inputBudget.absorbed) && validCumulativeHeat(inputBudget.emitted) &&
                validCumulativeHeat(inputBudget.radiogenic) &&
                (!time::areSimulationClocksEqual(start, {}) || inputBudget == ThermalBudget{}),
            "Invalid initial mantle accounts");
    if (time::areSimulationClocksEqual(state.clock, {})) {
        require(input.empty() && surfaceMass.empty() && time::areSimulationClocksEqual(start, {}),
                "Unexpected initial mantle flow");
        return {};
    }
    const auto& history = state.thermal;
    const auto next = nextThermalAnchor(start);
    const bool closed = history.appliedEnergyCounts.empty();
    require(validThermalInterval(start, start) && time::compareSimulationClocks(start, state.clock) < 0 &&
                (closed ? time::areSimulationClocksEqual(next, state.clock)
                        : (input.empty() && surfaceMass.empty() && inputBudget == ThermalBudget{} &&
                           time::areSimulationClocksEqual(history.anchor, start))),
            "Invalid mantle interval");
    SilicateColumnState columns;
    require(readSilicateColumns(state, columns) && columns.meltingIntervals.size() == mantleLayers,
            "Missing mantle stocks");
    auto expectedEnergy = columns.energyCounts;
    auto expectedMass = columns.massCounts;
    if (closed) {
        require(input.size() == expectedEnergy.size() && std::ranges::all_of(input,
                                                                             [](auto amount) {
                                                                                 return amount > 0;
                                                                             }),
                "Invalid closed mantle inputs");
        columns.energyCounts = input;
        require(restoreClosedSurface(*state.materials, columns, surfaceMass, time::areSimulationClocksEqual(start, {})),
                "Invalid closed surface masses");
    } else {
        for (std::size_t index = 0; index < expectedEnergy.size(); ++index) {
            require(!__builtin_add_overflow(expectedEnergy[index], history.appliedEnergyCounts[index],
                                            &expectedEnergy[index]),
                    "Invalid partial mantle energy");
        }
        auto surface = std::span(expectedMass).last(state.grid->totalCellCount);
        for (std::size_t cell = 0; cell < surface.size(); ++cell) {
            require(!__builtin_add_overflow(surface[cell], history.appliedSurfaceMassCounts[cell], &surface[cell]),
                    "Invalid partial surface mass");
        }
    }
    auto flow = std::make_shared<MantleFlow>();
    flow->start = start;
    flow->closedIntervalInputCounts = std::move(input);
    flow->closedIntervalSurfaceMassCounts = std::move(surfaceMass);
    flow->closedIntervalInputBudget = inputBudget;
    flow->durationSeconds = time::computeSimulationClockDifferenceSeconds(state.clock, start);
    const auto midpoint =
        time::advanceSimulationClock(start, time::computeSimulationClockDifferenceSeconds(next, start) / 2.);
    insolation::SpinProjection spin;
    const auto sunlight = insolation::meanSunlightWattsPerSquareMeter(*state.grid, planetOrbit(), midpoint, &spin);
    MantleWorkspace workspace;
    require(openingFaults && validFaultState(*openingFaults, *state.grid, start), "Invalid opening fault history");
    workspace.faults.state = *openingFaults;
    auto budget = closed ? inputBudget : history.anchorBudget;
    // Ignore any cached solution when checking an in-memory candidate for save.
    auto snapshot = state;
    auto materials = std::make_shared<PlanetMaterials>(*state.materials);
    materials->mantleFlow.reset();
    snapshot.materials = materials;
    const auto seconds = flow->durationSeconds;
    require(sunlight && advanceInterval(columns, snapshot, budget, *sunlight, start, seconds, flow.get(), workspace) &&
                columns.energyCounts == expectedEnergy && columns.massCounts == expectedMass &&
                columns.heightMeters == materials->inventory->surfaceDisplacementsMeters && budget == history.budget,
            "Inconsistent mantle energy, mass, height or interval");
    survey = surveyFaults(*state.grid, columns, *flow->faults);
    require(survey != nullptr, "Invalid reconstructed faults");
    return flow;
}

} // namespace derivean::simulation::planet
