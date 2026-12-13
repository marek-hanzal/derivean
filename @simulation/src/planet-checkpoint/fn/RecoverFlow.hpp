#pragma once

#include "insolation-mean/fn/MeanSunlight.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-archive/fn/Encoding.hpp"

namespace derivean::simulation::planet {

// Re-evaluate one interval from its physical inputs. Never deserialize
// velocities, transfer rates or other redundant, potentially stale fields.
[[nodiscard]] inline std::shared_ptr<const MantleFlow> recoverFlow(const PlanetState& state,
                                                                   time::SimulationClock start,
                                                                   std::vector<world::QuantityCount> input,
                                                                   ThermalBudget inputBudget) {
    using world::archive::require;
    require(validCumulativeHeat(inputBudget.absorbed) && validCumulativeHeat(inputBudget.emitted) &&
                validCumulativeHeat(inputBudget.radiogenic) &&
                (!time::areSimulationClocksEqual(start, {}) || inputBudget == ThermalBudget{}),
            "Invalid initial mantle accounts");
    if (time::areSimulationClocksEqual(state.clock, {})) {
        require(input.empty() && time::areSimulationClocksEqual(start, {}), "Unexpected initial mantle flow");
        return {};
    }
    const auto& history = state.thermal;
    const auto next = nextThermalAnchor(start);
    const bool closed = history.appliedEnergyCounts.empty();
    require(validThermalInterval(start, start) && time::compareSimulationClocks(start, state.clock) < 0 &&
                (closed ? time::areSimulationClocksEqual(next, state.clock)
                        : (input.empty() && inputBudget == ThermalBudget{} &&
                           time::areSimulationClocksEqual(history.anchor, start))),
            "Invalid mantle interval");
    SilicateColumnState columns;
    require(readSilicateColumns(state, columns) && columns.meltingIntervals.size() == mantleLayers,
            "Missing mantle stocks");
    auto expected = columns.energyCounts;
    if (closed) {
        require(input.size() == expected.size() && std::ranges::all_of(input,
                                                                       [](auto amount) {
                                                                           return amount > 0;
                                                                       }),
                "Invalid closed mantle inputs");
        columns.energyCounts = input;
    } else {
        for (std::size_t index = 0; index < expected.size(); ++index) {
            // readSilicateColumns already verified the inverse operation.
            expected[index] += history.appliedEnergyCounts[index];
        }
    }
    auto flow = std::make_shared<MantleFlow>();
    flow->start = start;
    flow->closedIntervalInputCounts = std::move(input);
    flow->closedIntervalInputBudget = inputBudget;
    flow->durationSeconds = time::computeSimulationClockDifferenceSeconds(state.clock, start);
    const auto midpoint =
        time::advanceSimulationClock(start, time::computeSimulationClockDifferenceSeconds(next, start) / 2.);
    insolation::SpinProjection spin;
    const auto sunlight = insolation::meanSunlightWattsPerSquareMeter(*state.grid, planetOrbit(), midpoint, &spin);
    std::vector<MantleResponse> responses;
    std::vector<double> conductances;
    auto budget = closed ? inputBudget : history.anchorBudget;
    // Ignore any cached solution when checking an in-memory candidate for save.
    auto snapshot = state;
    auto materials = std::make_shared<PlanetMaterials>(*state.materials);
    materials->mantleFlow.reset();
    snapshot.materials = materials;
    const auto seconds = flow->durationSeconds;
    require(sunlight && materials->contacts && diffuse(columns, *materials->contacts, seconds) &&
                mixMantle(columns, snapshot, seconds, start, flow.get(), responses, conductances) &&
                exchangeHeat(columns, budget, *state.grid, *sunlight, start, seconds) &&
                columns.energyCounts == expected && budget == history.budget,
            "Inconsistent mantle energy or interval");
    return flow;
}

} // namespace derivean::simulation::planet
