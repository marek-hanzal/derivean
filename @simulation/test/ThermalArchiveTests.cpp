#include "SimulationTestSupport.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/fn/PlanetState.hpp"
#include "thermal-history/fn/ThermalAccounting.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace derivean::simulation::test {
namespace {

using world::QuantityCount;

world::VolumeAddress firstSilicate(const world::WorldGrid& grid) {
    return world::columnAddress(grid, grid.transitionIntervals, 0);
}

world::VolumeAddress lastSilicate(const world::WorldGrid& grid) {
    return world::columnAddress(grid, grid.transitionIntervals + 3, grid.totalCellCount - 1);
}

// Archive arithmetic fixture only. The large common input/output cancels.
// Net change since assembly is +1 count at the anchor, then -7 J - 1 count
// at the saved instant. Rounding the gross amounts would erase both changes.
planet::PlanetState makeArchiveFixture() {
    auto state = planet::initializePlanet({.seed = 42}).value();
    const auto& grid = *state.grid;
    auto inventory = std::make_shared<world::MaterialInventory>(*state.materials->inventory);
    auto& first = world::writableBlock(*inventory, firstSilicate(grid)).portions.front().balance.internalEnergy;
    auto& last = world::writableBlock(*inventory, lastSilicate(grid)).portions.back().balance.internalEnergy;
    auto& history = state.thermal;
    constexpr QuantityCount common = world::UnsignedCount{1} << 110u;
    history.anchorBudget = {{common, 2}, {common + 1, 4}, {1, 3}};
    history.budget = {{common + 11, 1}, {common + 20, 7}, {2, 5}};
    history.anchor = {chronology::planetGenerationEnd.epochSeconds - 32., 32.};
    state.clock = {chronology::planetGenerationEnd.epochSeconds, 0.125};
    auto& applied = history.appliedEnergyCounts;
    applied.resize(4 * grid.totalCellCount);
    applied.front() = last / 2;
    applied.back() = -applied.front() - 7 * planet::thermalCountsPerJoule - 2;
    first += 1 + applied.front();
    last += applied.back();
    state.materials = std::make_shared<const planet::PlanetMaterials>(inventory, state.materials->hydrostaticProfile);
    return state;
}

void checkHistory(int& failures, const planet::PlanetState& state) {
    const auto& inventory = *state.materials->inventory;
    const auto& history = state.thermal;
    const auto accepts = [&](const planet::ThermalHistory& candidate, time::SimulationClock clock) {
        return planet::validatedPlanetProfile(inventory, clock, candidate).has_value();
    };
    auto changed = history;
    changed.appliedEnergyCounts.clear();
    changed.anchorBudget = changed.budget;
    requireSimulationCondition(failures, accepts(changed, chronology::planetGenerationEnd),
                               "Equal split instants with one budget and no partial changes form a closed step");
    requireSimulationCondition(failures, !accepts(changed, state.clock),
                               "An extra 0.125 s at a geological epoch requires the partial changes");
    ++changed.budget.absorbed.wholeJoules;
    ++changed.budget.emitted.wholeJoules;
    requireSimulationCondition(failures, !accepts(changed, history.anchor),
                               "A closed step cannot change its cumulative inputs and outputs");
    requireSimulationCondition(failures, !accepts(history, history.anchor),
                               "Reject retained partial changes at an exact anchor");
    requireSimulationCondition(failures, !accepts(history, planet::nextThermalAnchor(history.anchor)),
                               "Reject stale changes when the next boundary is reached");
    requireSimulationCondition(failures, !accepts(history, {state.clock.epochSeconds, -0.125}),
                               "The low clock term cannot place the saved instant before its anchor");
    changed = history;
    changed.anchor.localSeconds += 0.0625;
    requireSimulationCondition(failures, !accepts(changed, state.clock),
                               "Reject a noncanonical thermal boundary even before the saved instant");
    changed = history;
    changed.appliedEnergyCounts.pop_back();
    requireSimulationCondition(failures, !accepts(changed, state.clock), "Each silicate needs its own signed change");
    changed = history;
    changed.appliedEnergyCounts.front() = static_cast<QuantityCount>(world::UnsignedCount{1} << 127u);
    requireSimulationCondition(failures, !accepts(changed, state.clock),
                               "Reject signed overflow recovering the anchor");
    changed = history;
    ++changed.anchorBudget.radiogenic.fractionalCounts;
    requireSimulationCondition(failures, !accepts(changed, state.clock), "Reject one spurious anchor budget count");
    changed = history;
    changed.anchorBudget.absorbed.wholeJoules += 12;
    changed.anchorBudget.emitted.wholeJoules += 12;
    requireSimulationCondition(failures, !accepts(changed, state.clock),
                               "Cumulative absorption cannot fall even when both net balances match");
    changed = history;
    --changed.budget.radiogenic.wholeJoules;
    changed.budget.radiogenic.fractionalCounts += planet::thermalCountsPerJoule;
    requireSimulationCondition(failures, !accepts(changed, state.clock), "Reject an uncarried whole joule");
    changed = history;
    ++changed.anchorBudget.emitted.wholeJoules;
    changed.anchorBudget.emitted.fractionalCounts -= planet::thermalCountsPerJoule;
    requireSimulationCondition(failures, !accepts(changed, state.clock), "Reject negative fractional counts");
    changed = history;
    changed.anchorBudget.radiogenic.wholeJoules = -1;
    changed.anchorBudget.absorbed.wholeJoules += 2;
    requireSimulationCondition(failures, !accepts(changed, state.clock), "Reject a negative cumulative source");

    changed = history;
    changed.anchor = {};
    changed.anchorBudget = {};
    ++changed.appliedEnergyCounts.front();
    requireSimulationCondition(failures, accepts(changed, {0.125}),
                               "An unfinished first interval can carry energy beyond the initial local envelope");
    changed.anchorBudget.absorbed = changed.anchorBudget.emitted = {1, 0};
    requireSimulationCondition(failures, !accepts(changed, {0.125}),
                               "At the origin even a pair of cancelling gross flows is invalid");
    changed.anchorBudget = {};
    changed.appliedEnergyCounts.back() += changed.appliedEnergyCounts.front();
    changed.appliedEnergyCounts.front() = 0;
    requireSimulationCondition(failures, !accepts(changed, {0.125}),
                               "The reconstructed initial silicate still obeys its local energy envelope");
}

void checkPortions(int& failures, const planet::PlanetState& state) {
    const auto& grid = *state.grid;
    auto inventory = *state.materials->inventory;
    auto& first = world::writableBlock(inventory, firstSilicate(grid)).portions.front().balance.internalEnergy;
    auto& last = world::writableBlock(inventory, lastSilicate(grid)).portions.back().balance.internalEnergy;
    auto changed = state.thermal;
    changed.appliedEnergyCounts.back() -= first - changed.appliedEnergyCounts.front();
    changed.appliedEnergyCounts.front() = first;
    requireSimulationCondition(failures, !planet::validatedPlanetProfile(inventory, state.clock, changed),
                               "A balanced partial transfer cannot hide a zero-energy anchor portion");
    first += last;
    last = 0;
    requireSimulationCondition(failures, !planet::validatedPlanetProfile(inventory, state.clock, state.thermal),
                               "A balanced redistribution cannot hide a zero-energy current portion");

    auto touchedMetal = *state.materials->inventory;
    auto& metal = world::writableBlock(touchedMetal, {world::centerBlock, {0, 0, 0}}).portions;
    const auto shift = metal.front().balance.internalEnergy / 2;
    metal.front().balance.internalEnergy -= shift;
    metal.back().balance.internalEnergy += shift;
    requireSimulationCondition(failures, !planet::validatedPlanetProfile(touchedMetal, state.clock, state.thermal),
                               "The initial energy envelope still applies to every metal portion after evolution");

    auto reassigned = *state.materials->inventory;
    auto& owners = world::writableBlock(reassigned, firstSilicate(grid)).portions;
    std::swap(owners.front().identifier, owners.back().identifier);
    requireSimulationCondition(failures, !planet::validatedPlanetProfile(reassigned, state.clock, state.thermal),
                               "Two silicate portions cannot swap identities during a partial step");
    std::swap(owners.front().identifier, owners.back().identifier);
    ++owners.front().balance.mass;
    --owners.back().balance.mass;
    requireSimulationCondition(failures, !planet::validatedPlanetProfile(reassigned, state.clock, state.thermal),
                               "A balanced transfer of one mass count violates the fixed portion masses");
}

void checkThermalArchive(int& failures, const std::filesystem::path& path, const planet::PlanetState& state) {
    planet::saveCheckpoint(path, state, 3, 2, 1);
    auto invalid = state;
    ++invalid.thermal.budget.absorbed.fractionalCounts;
    bool rejected = false;
    try {
        planet::saveCheckpoint(path, invalid, 4, 3, 1);
    } catch (const std::runtime_error& error) {
        rejected = std::string_view(error.what()).contains("Invalid checkpoint materials");
    }
    const auto restored = planet::loadCheckpoint(path, 1);
    const auto& thermal = restored.planet.thermal;
    requireSimulationCondition(failures, rejected && restored.revision == 3 && thermal.budget == state.thermal.budget,
                               "An unbalanced final count cannot replace the last valid archive");
    requireSimulationCondition(failures,
                               !restored.planet.incidentSolarEnergy &&
                                   restored.planet.clock.epochSeconds == state.clock.epochSeconds &&
                                   restored.planet.clock.localSeconds == state.clock.localSeconds &&
                                   thermal.anchor.epochSeconds == state.thermal.anchor.epochSeconds &&
                                   thermal.anchor.localSeconds == state.thermal.anchor.localSeconds &&
                                   thermal.anchorBudget == state.thermal.anchorBudget &&
                                   thermal.appliedEnergyCounts == state.thermal.appliedEnergyCounts,
                               "Both split clocks, large cancelling budgets and signed partial changes round-trip");
    const auto& inventory = *state.materials->inventory;
    auto continuation = world::loadInventory(path, inventory.definitions, 1).second;
    // The final v12 field is the vector of signed little-endian changes.
    continuation.at(continuation.size() - sizeof(QuantityCount)) ^= std::byte{1};
    world::saveInventory(path, inventory, continuation, 1);
    rejected = false;
    try {
        static_cast<void>(planet::loadCheckpoint(path, 1));
    } catch (const std::runtime_error& error) {
        rejected = std::string_view(error.what()).contains("Invalid checkpoint materials");
    }
    requireSimulationCondition(failures, rejected,
                               "Reject a checksummed archive with one altered anchor count and valid current energy");
}

} // namespace

int runThermalArchiveTests() {
    int failures = 0;
    const auto state = makeArchiveFixture();
    checkHistory(failures, state);
    checkPortions(failures, state);
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    directory /= ".out/simulation";
    std::filesystem::create_directories(directory);
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = directory / ("thermal-" + std::to_string(stamp) + ".world");
    // Retain a large common offset in both budgets and advance from the
    // manufactured anchor so the last interval can also be replayed.
    auto anchor = planet::initializePlanet({.seed = 42}).value();
    anchor.clock = chronology::planetGenerationEnd;
    anchor.thermal.anchor = state.thermal.anchor;
    constexpr QuantityCount common = world::UnsignedCount{1} << 110u;
    anchor.thermal.anchorBudget = {{common, 2}, {common, 2}, {}};
    anchor.thermal.budget = anchor.thermal.anchorBudget;
    auto advanced = planet::advancePlanet(anchor, state.clock).value();
    advanced.incidentSolarEnergy.reset();
    checkThermalArchive(failures, path, advanced);
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
