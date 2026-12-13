// 295 lines. One replay fixture checks flow identity, stock changes and continuation at both interval endpoints.
#include "LiquidBoundary.hpp"
#include "SimulationTestSupport.hpp"
#include "fault-history/fn/FaultHistory.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "planet/fn/PlanetState.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "thermal-history/fn/ThermalAccounting.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <span>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test {
namespace {

bool equalFlow(const planet::PlanetState& first, const planet::PlanetState& second) {
    const auto& left = first.materials->mantleFlow;
    const auto& right = second.materials->mantleFlow;
    return left && right && left->faults && right->faults && left->openingFaults && right->openingFaults &&
           planet::sameFaultState(*left->faults, *right->faults) &&
           planet::sameFaultState(*left->openingFaults, *right->openingFaults) &&
           time::areSimulationClocksEqual(left->start, right->start) &&
           left->durationSeconds == right->durationSeconds && left->outwardHeatCounts == right->outwardHeatCounts &&
           *left->responses == *right->responses && *left->motions == *right->motions &&
           left->closedIntervalInputCounts == right->closedIntervalInputCounts &&
           left->closedIntervalInputBudget == right->closedIntervalInputBudget &&
           left->closedIntervalSurfaceMassCounts == right->closedIntervalSurfaceMassCounts &&
           left->lavaPulses == right->lavaPulses && left->openingMagma == right->openingMagma &&
           left->magmaPaths == right->magmaPaths &&
           first.materials->inventory->magma == second.materials->inventory->magma &&
           left->transfers == right->transfers && left->surfaceTransfers == right->surfaceTransfers &&
           left->sheetTransfers == right->sheetTransfers && left->basalTransfers == right->basalTransfers &&
           left->openingDynamicSupportMeters == right->openingDynamicSupportMeters &&
           left->openingUpperSupportMeters == right->openingUpperSupportMeters &&
           left->openingBasalDisplacementsMeters == right->openingBasalDisplacementsMeters &&
           left->openingHeightsMeters == right->openingHeightsMeters &&
           first.thermal.appliedSurfaceMassCounts == second.thermal.appliedSurfaceMassCounts &&
           *left->upperResistancePascalsPerVolumeRate == *right->upperResistancePascalsPerVolumeRate &&
           *left->loopRatesCubicMetersPerSecond == *right->loopRatesCubicMetersPerSecond &&
           first.materials->inventory->basalDisplacementsMeters ==
               second.materials->inventory->basalDisplacementsMeters &&
           first.materials->inventory->surfaceDisplacementsMeters ==
               second.materials->inventory->surfaceDisplacementsMeters &&
           *left->conductanceWattsPerKelvin == *right->conductanceWattsPerKelvin;
}

bool matchesStockChanges(const planet::PlanetState& state) {
    const auto& flow = *state.materials->mantleFlow;
    const auto& network = *state.materials->network;
    const auto width = state.grid->totalCellCount;
    const auto active = flow.sheetTransfers.size() - std::ranges::count(flow.sheetTransfers, 0);
    if (!active || flow.transfers.size() != network.faces.size() ||
        flow.sheetTransfers.size() != network.edges.size() || flow.basalTransfers.size() != network.edges.size() ||
        flow.surfaceTransfers.size() != network.edges.size()) {
        return false;
    }
    if (currentTest.verbose) {
        std::printf("Seed %llu, %.0f s, %zu of %zu walls carry sheet mass after reload\n",
                    static_cast<unsigned long long>(state.configuration.seed), flow.durationSeconds, active,
                    network.edges.size());
    }
    const auto& inventory = *state.materials->inventory;
    if (currentTest.verbose) {
        std::printf("Magma outlets %zu, lava pulses %zu, paths %zu\n", inventory.magma.outlets.size(),
                    flow.lavaPulses.size(), flow.magmaPaths.size());
    }
    if (!inventory.terrain || (inventory.magma.outlets.empty() && flow.lavaPulses.empty())) {
        return false;
    }
    for (const auto& pulse : flow.lavaPulses) {
        const auto marker = pulse.markerIndex;
        const auto path = std::ranges::find(flow.magmaPaths, marker, &planet::MagmaPath::markerIndex);
        const auto deposit = std::ranges::find(inventory.magma.lava, marker, &world::LavaDeposit::markerIndex);
        if (path == flow.magmaPaths.end() || path->transfer.delivered != pulse.delivered ||
            deposit == inventory.magma.lava.end() || deposit->delivered.mass < pulse.delivered.mass ||
            world::terrainColumn(*inventory.terrain, path->direction).faultMarkerIndex != marker) {
            return false;
        }
    }
    for (const auto& outlet : inventory.magma.outlets) {
        if (!inventory.terrain ||
            world::terrainColumn(*inventory.terrain, outlet.direction).surfaceHeightMeters != outlet.heightMeters) {
            return false;
        }
    }
    // Reconstruct from accepted lateral budgets and each distinct radial extraction.
    std::vector<world::QuantityCount> changes(4 * width);
    for (std::size_t face = 0; face < network.faces.size(); ++face) {
        const auto [first, second] = network.faces[face];
        changes[first] -= flow.transfers[face].mass;
        changes[second] += flow.transfers[face].mass;
    }
    std::vector<world::QuantityCount> budgets(4 * width);
    for (std::size_t edge = 0; edge < network.edges.size(); ++edge) {
        const auto& wall = network.edges[edge];
        budgets[2 * width + wall.first] -= flow.basalTransfers[edge];
        budgets[2 * width + wall.second] += flow.basalTransfers[edge];
        budgets[3 * width + wall.first] -= flow.surfaceTransfers[edge];
        budgets[3 * width + wall.second] += flow.surfaceTransfers[edge];
    }
    for (const auto& path : flow.magmaPaths) {
        budgets.at(2 * width + path.cellIndex) -= path.transfer.extracted.mass;
        budgets.at(3 * width + path.cellIndex) += path.transfer.extracted.mass;
    }
    if (changes != budgets) {
        return false;
    }
    if (!state.thermal.appliedSurfaceMassCounts.empty()) {
        return std::ranges::equal(std::span(changes).last(2 * width), state.thermal.appliedSurfaceMassCounts);
    }
    planet::SilicateColumnState closed;
    if (flow.closedIntervalSurfaceMassCounts.size() != 2 * width || !planet::readSilicateColumns(state, closed)) {
        return false;
    }
    for (std::size_t index = 0; index < 2 * width; ++index) {
        if (closed.massCounts.at(2 * width + index) - flow.closedIntervalSurfaceMassCounts[index] !=
            changes[2 * width + index]) {
            return false;
        }
    }
    return true;
}

void checkSheetReplay(int& failures, const std::filesystem::path& path, planet::PlanetState hot) {
    // Start the hot fixture on a boundary with a long enough interval for
    // radiative cooling to connect the sheet. No historic flow is prescribed.
    hot.clock = hot.thermal.anchor = {0x1p40};
    setLiquidBoundary(hot);
    if (!planet::evaluatePlanet(hot)) {
        throw std::runtime_error("Cannot prepare the sheet replay boundary");
    }
    const auto cooled = planet::advancePlanet(hot, planet::nextThermalAnchor(hot.clock)).value();
    const auto middle = time::advanceSimulationClock(cooled.clock, planet::thermalIntervalSeconds(cooled.clock) / 2.);
    const auto end = planet::nextThermalAnchor(cooled.clock);
    const auto replay = [&](const planet::PlanetState& state) {
        planet::saveCheckpoint(path, state, 3, 2, 1);
        auto loaded = planet::loadCheckpoint(path, 1).planet;
        std::filesystem::remove(path);
        return loaded;
    };
    const auto partial = planet::advancePlanet(cooled, middle).value();
    const auto restored = replay(partial);
    requireSimulationCondition(
        failures, equalFlow(partial, restored) && matchesStockChanges(restored),
        "Partial sheet, exposed magma and lava profiles and signed transfers match after replay");
    const auto direct = planet::advancePlanet(cooled, end).value();
    // At 10^-30 s the wall temperature cannot change at binary64 precision.
    // The opening must not jump across the boundary of a completed pulse.
    const auto instant = planet::advancePlanet(direct, time::advanceSimulationClock(end, 1.e-30)).value();
    const auto& markers = direct.materials->mantleFlow->faults->markers;
    const auto& after = instant.materials->mantleFlow->faults->markers;
    const auto sameOpening = [](const auto& before, const auto& later) {
        return before.response.openingMeters == later.response.openingMeters;
    };
    requireSimulationCondition(failures, std::ranges::equal(markers, after, sameOpening),
                               "A completed hot transfer causes no instantaneous change of fault opening");
    const auto resumed = replay(planet::advancePlanet(restored, end).value());
    requireSimulationCondition(
        failures, equalFlow(direct, resumed) && matchesStockChanges(resumed),
        "Closed replay reproduces sheet transport, exposed magma and lava profiles and all stock changes");
}

void checkUniformMantle(int& failures, planet::PlanetState initial) {
    auto inventory = planet::makeInitialInventory(initial.grid, std::nullopt).value();
    auto profile = planet::deriveHydrostaticProfile(inventory);
    initial.materials = planet::buildPlanetMaterials(inventory, profile);
    const auto still = planet::advancePlanet(initial, {4.}).value();
    const auto& flow = *still.materials->mantleFlow;
    requireSimulationCondition(failures,
                               std::ranges::all_of(*flow.responses,
                                                   [](const auto& response) {
                                                       return response.buoyancyMetersPerSecondSquared == 0.;
                                                   }) &&
                                   std::ranges::all_of(*flow.motions,
                                                       [](const auto& motion) {
                                                           return motion == planet::MantleMotion{};
                                                       }),
                               "At 4 MJ/kg in every stock, all velocities and all six face rates must vanish");

    requireSimulationCondition(failures,
                               std::ranges::all_of(flow.transfers,
                                                   [](const auto& transfer) {
                                                       return transfer == world::MaterialBalance{};
                                                   }) &&
                                   std::ranges::all_of(still.materials->inventory->surfaceDisplacementsMeters,
                                                       [](double height) {
                                                           return height == 0.;
                                                       }),
                               "No motion or elevation without physical forcing");

    // Exchange one millionth of a joule per kilogram between two neighbours.
    const auto& grid = *initial.grid;
    const auto address = world::columnAddress(grid, grid.transitionIntervals + 2, 0);
    auto& block = world::writableBlock(inventory, address);
    auto& first = block.portions.at(block.ranges.at(0).first).balance;
    auto& second = block.portions.at(block.ranges.at(1).first).balance;
    world::QuantityCount heat{};
    const bool quantized = world::quantizeHeat(world::massKilograms(first) * 1.e-6, heat);
    first.internalEnergy += heat;
    second.internalEnergy -= heat;
    initial.materials = planet::buildPlanetMaterials(std::move(inventory), std::move(profile));
    const auto perturbed = planet::advancePlanet(initial, {4.}).value();
    const auto& moving = *perturbed.materials->mantleFlow;
    const auto index = 2 * grid.totalCellCount;
    requireSimulationCondition(failures,
                               quantized && moving.responses->at(index).buoyancyMetersPerSecondSquared > 0. &&
                                   moving.responses->at(index + 1).buoyancyMetersPerSecondSquared < 0. &&
                                   moving.motions->at(index) != planet::MantleMotion{},
                               "A small conservative heat transfer must still start circulation");
}

} // namespace

int runMantleHistoryTests() {
    int failures{};
    const auto initial = planet::initializePlanet({.seed = 42}).value();
    checkUniformMantle(failures, initial);
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = directory / ".out/simulation" / ("mantle-" + std::to_string(stamp) + ".world");
    checkSheetReplay(failures, path, initial);
    const auto boundary = planet::nextThermalAnchor({});
    const auto shortStep = planet::advancePlanet(initial, {0.125}).value();
    const auto partial = planet::advancePlanet(shortStep, {0.5}).value();
    const auto direct = planet::advancePlanet(initial, {0.5}).value();
    requireSimulationCondition(failures,
                               !initial.materials->mantleFlow && equalFlow(partial, direct) &&
                                   partial.materials->mantleFlow->durationSeconds == 0.5 &&
                                   partial.materials->mantleFlow->closedIntervalInputCounts.empty() &&
                                   shortStep.materials->mantleFlow->motions == partial.materials->mantleFlow->motions,
                               "A stop reuses only the left endpoint and preserves the whole mixing interval");
    const auto finished = planet::advancePlanet(partial, boundary).value();
    const auto& flow = *finished.materials->mantleFlow;
    requireSimulationCondition(failures,
                               equalFlow(finished, planet::advancePlanet(initial, boundary).value()) &&
                                   flow.closedIntervalInputCounts.size() == 4 * initial.grid->totalCellCount,
                               "A completed interval retains exactly one input per mantle stock");
    planet::saveCheckpoint(path, finished, 5, 4, 1);
    auto invalid = finished;
    auto materials = std::make_shared<planet::PlanetMaterials>(*finished.materials);
    auto changed = std::make_shared<planet::MantleFlow>(flow);
    invalid.materials = materials;
    materials->mantleFlow = changed;
    ++changed->closedIntervalInputCounts.front();
    --changed->closedIntervalInputCounts.back();
    bool rejected = false;
    try {
        planet::saveCheckpoint(path, invalid, 6, 5, 1);
    } catch (const std::runtime_error& error) {
        rejected = std::string_view(error.what()).contains("Inconsistent mantle energy");
    }
    auto restored = planet::loadCheckpoint(path, 1);
    std::filesystem::remove(path);
    requireSimulationCondition(failures, rejected && restored.revision == 5 && equalFlow(finished, restored.planet),
                               "Reject opposite single-count edits and restore all rates at a closed boundary");
    invalid = finished;
    auto& budget = invalid.thermal.budget;
    const bool subtracted = planet::subtractThermalAmount(budget.emitted, budget.absorbed);
    budget.absorbed = {};
    invalid.thermal.anchorBudget = budget;
    rejected = false;
    try {
        planet::saveCheckpoint(path, invalid, 6, 5, 1);
    } catch (const std::runtime_error& error) {
        rejected = std::string_view(error.what()).contains("Inconsistent mantle energy");
    }
    std::filesystem::remove(path);
    requireSimulationCondition(failures, subtracted && rejected,
                               "Reject offsetting edits to absorbed and emitted heat at an exact boundary");
    const auto later = time::advanceSimulationClock(boundary, 0.125);
    const auto resumed = planet::advancePlanet(restored.planet, later).value();
    requireSimulationCondition(failures,
                               equalFlow(resumed, planet::advancePlanet(initial, later).value()) &&
                                   time::areSimulationClocksEqual(resumed.materials->mantleFlow->start, boundary) &&
                                   resumed.materials->mantleFlow->durationSeconds == 0.125,
                               "Continuation starts a new physical interval exactly once");
    return failures;
}

} // namespace derivean::simulation::test
