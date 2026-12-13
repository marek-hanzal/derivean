#pragma once

#include "hydrostatics/fn/ShellMasses.hpp"
#include "insolation-mean/fn/MeanSunlight.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-magma/fn/ValidateMagma.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <span>

namespace derivean::simulation::planet {

// readSilicateColumns returns the anchor. At a closed boundary this is
// the final stock, otherwise it is the stock before the signed changes.
[[nodiscard]] inline bool recoverSurfaceMasses(const PlanetMaterials& materials, SilicateColumnState& columns,
                                               std::span<world::QuantityCount> expectedMass,
                                               std::span<const world::QuantityCount> recorded,
                                               const world::MagmaInventory& openingMagma, bool closed, bool initial) {
    const auto& grid = *materials.inventory->grid;
    const std::size_t width = grid.totalCellCount;
    const auto openingExtraction = extractedMagmaMassCounts(grid, openingMagma);
    const auto closingExtraction = extractedMagmaMassCounts(grid, materials.inventory->magma);
    if (!openingExtraction || !closingExtraction || *closingExtraction < *openingExtraction || !materials.network ||
        recorded.size() != 2 * width || columns.massCounts.size() < recorded.size() ||
        expectedMass.size() != columns.massCounts.size()) {
        return false;
    }
    auto opening = std::span(columns.massCounts).last(recorded.size());
    auto closing = expectedMass.last(recorded.size());
    const auto& network = *materials.network;
    // Compare both endpoints to assembly. An unrecorded transfer already
    // present at the opening would cancel in an interval difference.
    const auto recoverShell = [&](std::size_t index, std::span<const world::QuantityCount> reference,
                                  world::QuantityCount expectedOpeningChange,
                                  world::QuantityCount expectedClosingChange) {
        if (reference.size() != width) {
            return false;
        }
        world::QuantityCount openingChange{}, closingChange{};
        for (const auto assembled : reference) {
            if (closed) {
                opening[index] = recorded[index];
            } else if (__builtin_add_overflow(opening[index], recorded[index], &closing[index])) {
                return false;
            }
            if (assembled <= 0 || opening[index] <= 0 || closing[index] <= 0 ||
                (initial && opening[index] != assembled) ||
                __builtin_add_overflow(openingChange, opening[index] - assembled, &openingChange) ||
                __builtin_add_overflow(closingChange, closing[index] - assembled, &closingChange)) {
                return false;
            }
            ++index;
        }
        return openingChange == expectedOpeningChange && closingChange == expectedClosingChange;
    };
    return recoverShell(0, network.referenceBasalMassCounts, -*openingExtraction, -*closingExtraction) &&
           recoverShell(width, network.referenceSurfaceMassCounts, *openingExtraction, *closingExtraction) &&
           (!closed || restoreSurfaceColumns(materials, columns));
}

// readSilicateColumns has already checked that each surface root has one portion.
[[nodiscard]] inline world::MaterialBalance& openingHostBalance(world::MaterialInventory& opening, std::uint32_t host) {
    const auto& grid = *opening.grid;
    const auto plane = grid.transitionIntervals + static_cast<std::uint32_t>(mantleLayers - 1);
    auto& block = world::writableBlock(opening, world::columnAddress(grid, plane, host));
    const auto& range = block.ranges.at(host % (grid.panelWidth * grid.panelWidth));
    return block.portions.at(range.first).balance;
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
        openingHostBalance(opening, host).mass = outerMass[host];
    }
    return world::validUnderthrusts(opening);
}

// Test outlet reservations against their own opening mass and energy. A
// bad reservation could otherwise disappear during cooling before validation.
[[nodiscard]] inline bool validOpeningMagma(const world::MaterialInventory& current, const SilicateColumnState& columns,
                                            const world::MagmaInventory& magma) {
    if (!current.grid || !world::validMagma(*current.grid, magma)) {
        return false;
    }
    if (magma.outlets.empty()) {
        return true;
    }
    const auto& grid = *current.grid;
    if (columns.massCounts.size() < grid.totalCellCount || columns.energyCounts.size() != columns.massCounts.size()) {
        return false;
    }
    auto opening = current;
    opening.magma = magma;
    const auto first = columns.massCounts.size() - grid.totalCellCount;
    for (const auto& outlet : magma.outlets) {
        const auto host = outlet.cellIndex;
        auto& balance = openingHostBalance(opening, host);
        balance.mass = columns.massCounts[first + host];
        balance.internalEnergy = columns.energyCounts[first + host];
    }
    return world::validMagma(opening);
}

[[nodiscard]] inline bool exposedOpeningMagma(const world::WorldGrid& grid, const SilicateColumnState& columns,
                                              const world::MagmaInventory& magma, const FaultState& faults,
                                              double densityKilogramsPerCubicMeter) {
    // Check cold deposits before replay can redistribute an overfilled channel.
    if (magma.outlets.empty() && magma.lava.empty()) {
        return true;
    }
    const auto terrain = reconstructTerrain(grid, columns.heightMeters, columns.basalDisplacementsMeters, faults,
                                            {magma.lava, densityKilogramsPerCubicMeter});
    return terrain && *terrain && std::ranges::all_of(magma.outlets, [&](const auto& outlet) {
               return world::terrainColumn(**terrain, outlet.direction).surfaceHeightMeters == outlet.heightMeters;
           });
}

// Re-evaluate one interval from its physical inputs. Never deserialize
// velocities, transfer rates or other redundant, potentially stale fields.
[[nodiscard]] inline std::shared_ptr<const MantleFlow> recoverFlow(
    const PlanetState& state, time::SimulationClock start, std::vector<world::QuantityCount> input,
    std::vector<world::QuantityCount> surfaceMass, ThermalBudget inputBudget, const FaultState* openingFaults,
    const std::vector<world::Underthrust>& openingUnderthrusts, const world::MagmaInventory& openingMagma,
    std::shared_ptr<const FaultSurvey>& survey) {
    using world::archive::require;
    require(validCumulativeHeat(inputBudget.absorbed) && validCumulativeHeat(inputBudget.emitted) &&
                validCumulativeHeat(inputBudget.radiogenic) &&
                (!time::areSimulationClocksEqual(start, {}) || inputBudget == ThermalBudget{}),
            "Invalid initial mantle accounts");
    require(!time::areSimulationClocksEqual(start, {}) || openingUnderthrusts.empty(),
            "Unexpected initial opening underthrusts");
    require(!time::areSimulationClocksEqual(start, {}) || openingMagma == world::MagmaInventory{},
            "Unexpected initial opening magma");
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
                                 closed ? surfaceMass : history.appliedSurfaceMassCounts, openingMagma, closed,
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
    require(validOpeningMagma(*state.materials->inventory, columns, openingMagma) &&
                exposedOpeningMagma(*state.grid, columns, openingMagma, *openingFaults,
                                    state.materials->network->densityKilogramsPerCubicMeter),
            "Invalid opening magma");
    workspace.magma = openingMagma;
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
    require(flow->openingMagma == openingMagma && workspace.magma == materials->inventory->magma,
            "Inconsistent mantle magma");
    survey = surveyFaults(*state.grid, columns, *flow->faults, workspace.magma.outlets);
    require(survey != nullptr, "Invalid reconstructed faults");
    return flow;
}

} // namespace derivean::simulation::planet
