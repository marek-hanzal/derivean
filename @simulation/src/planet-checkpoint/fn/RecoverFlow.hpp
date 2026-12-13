#pragma once

#include "insolation-mean/fn/MeanSunlight.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <span>

namespace derivean::simulation::planet {

// readSilicateColumns returns the anchor. At a closed boundary this is
// the final stock, otherwise it is the stock before the signed changes.
[[nodiscard]] inline bool recoverSurfaceMasses(const PlanetMaterials& materials, SilicateColumnState& columns,
                                               std::span<world::QuantityCount> expectedMass,
                                               std::span<const world::QuantityCount> recorded, bool closed,
                                               bool initial) {
    const std::size_t width = materials.inventory->grid->totalCellCount;
    if (!materials.network || recorded.size() != 2 * width || columns.massCounts.size() < recorded.size() ||
        expectedMass.size() != columns.massCounts.size()) {
        return false;
    }
    auto opening = std::span(columns.massCounts).last(recorded.size());
    auto closing = expectedMass.last(recorded.size());
    const auto& network = *materials.network;
    std::size_t index = 0;
    for (const auto* reference : {&network.referenceBasalMassCounts, &network.referenceSurfaceMassCounts}) {
        if (reference->size() != width) {
            return false;
        }
        // Lateral exchange preserves each shell separately. A leak between
        // shells can leave their combined mass and even the surface unchanged.
        world::QuantityCount change{};
        for (const auto assembled : *reference) {
            if (closed) {
                opening[index] = recorded[index];
            } else if (__builtin_add_overflow(opening[index], recorded[index], &closing[index])) {
                return false;
            }
            if (opening[index] <= 0 || closing[index] <= 0 || (initial && opening[index] != assembled) ||
                __builtin_add_overflow(change, closing[index] - opening[index], &change)) {
                return false;
            }
            ++index;
        }
        if (change != 0) {
            return false;
        }
    }
    return !closed || restoreSurfaceColumns(materials, columns);
}

// A transfer can shrink or enlarge the host before the saved endpoint.
// Validate each opening subset against the recovered stock and both opening
// interfaces. Only the affected outer planes detach from the saved inventory.
[[nodiscard]] inline bool validOpeningUnderthrusts(const world::MaterialInventory& current,
                                                   const SilicateColumnState& columns,
                                                   const std::vector<world::Underthrust>& records) {
    if (records.empty()) {
        return true;
    }
    if (!current.grid || columns.massCounts.size() < current.grid->totalCellCount) {
        return false;
    }
    const auto& grid = *current.grid;
    const auto outerMass = std::span(columns.massCounts).last(grid.totalCellCount);
    const auto plane = grid.transitionIntervals + static_cast<std::uint32_t>(mantleLayers - 1);
    const auto planeSize = grid.panelWidth * grid.panelWidth;
    auto opening = current;
    opening.terrain.reset();
    opening.surfaceDisplacementsMeters = columns.heightMeters;
    opening.basalDisplacementsMeters = columns.basalDisplacementsMeters;
    opening.underthrusts = records;
    for (const auto& record : records) {
        const auto host = record.hostCellIndex;
        if (host >= grid.totalCellCount) {
            return false;
        }
        auto& block = world::writableBlock(opening, world::columnAddress(grid, plane, host));
        block.portions.at(block.ranges.at(host % planeSize).first).balance.mass = outerMass[host];
    }
    return world::validUnderthrusts(opening);
}

// Re-evaluate one interval from its physical inputs. Never deserialize
// velocities, transfer rates or other redundant, potentially stale fields.
[[nodiscard]] inline std::shared_ptr<const MantleFlow> recoverFlow(
    const PlanetState& state, time::SimulationClock start, std::vector<world::QuantityCount> input,
    std::vector<world::QuantityCount> surfaceMass, ThermalBudget inputBudget, const FaultState* openingFaults,
    const std::vector<world::Underthrust>& openingUnderthrusts, std::shared_ptr<const FaultSurvey>& survey) {
    using world::archive::require;
    require(validCumulativeHeat(inputBudget.absorbed) && validCumulativeHeat(inputBudget.emitted) &&
                validCumulativeHeat(inputBudget.radiogenic) &&
                (!time::areSimulationClocksEqual(start, {}) || inputBudget == ThermalBudget{}),
            "Invalid initial mantle accounts");
    require(!time::areSimulationClocksEqual(start, {}) || openingUnderthrusts.empty(),
            "Unexpected initial opening underthrusts");
    const auto& history = state.thermal;
    if (time::areSimulationClocksEqual(state.clock, {})) {
        require(input.empty() && surfaceMass.empty() && history.appliedSurfaceMassCounts.empty() &&
                    history.appliedEnergyCounts.empty() && time::areSimulationClocksEqual(start, {}),
                "Unexpected initial mantle flow");
        return {};
    }
    const auto next = nextThermalAnchor(start);
    const bool closed = time::areSimulationClocksEqual(history.anchor, state.clock);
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
    } else {
        for (std::size_t index = 0; index < expectedEnergy.size(); ++index) {
            require(!__builtin_add_overflow(expectedEnergy[index], history.appliedEnergyCounts[index],
                                            &expectedEnergy[index]),
                    "Invalid partial mantle energy");
        }
    }
    require(recoverSurfaceMasses(*state.materials, columns, expectedMass,
                                 closed ? surfaceMass : history.appliedSurfaceMassCounts, closed,
                                 time::areSimulationClocksEqual(start, {})),
            closed ? "Invalid closed surface masses" : "Invalid partial surface masses");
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
    require(validOpeningUnderthrusts(*state.materials->inventory, columns, openingUnderthrusts),
            "Invalid opening underthrusts");
    workspace.underthrusts = openingUnderthrusts;
    auto budget = closed ? inputBudget : history.anchorBudget;
    // Ignore any cached solution when checking an in-memory candidate for save.
    auto snapshot = state;
    auto materials = std::make_shared<PlanetMaterials>(*state.materials);
    materials->mantleFlow.reset();
    snapshot.materials = materials;
    const auto seconds = flow->durationSeconds;
    require(sunlight && advanceInterval(columns, snapshot, budget, *sunlight, start, seconds, flow.get(), workspace) &&
                columns.energyCounts == expectedEnergy && columns.massCounts == expectedMass &&
                columns.basalDisplacementsMeters == materials->inventory->basalDisplacementsMeters &&
                columns.heightMeters == materials->inventory->surfaceDisplacementsMeters && budget == history.budget,
            "Inconsistent mantle energy, mass, height or interval");
    require(flow->openingUnderthrusts == openingUnderthrusts &&
                workspace.underthrusts == materials->inventory->underthrusts,
            "Inconsistent mantle underthrusts");
    survey = surveyFaults(*state.grid, columns, *flow->faults);
    require(survey != nullptr, "Invalid reconstructed faults");
    return flow;
}

} // namespace derivean::simulation::planet
