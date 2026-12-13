// 486 lines. A shared archive fixture checks both endpoints and the exact inputs required to replay the last interval.
#include "LiquidBoundary.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/fn/PlanetState.hpp"
#include "plate-survey/schema/PlateSurvey.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "thermal-history/fn/ThermalAccounting.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <span>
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
    history.appliedSurfaceMassCounts.resize(2 * grid.totalCellCount);
    inventory->basalDisplacementsMeters.resize(grid.totalCellCount);
    inventory->surfaceDisplacementsMeters.resize(grid.totalCellCount);
    applied.front() = last / 2;
    applied.back() = -applied.front() - 7 * planet::thermalCountsPerJoule - 2;
    first += 1 + applied.front();
    last += applied.back();
    auto materials = std::make_shared<planet::PlanetMaterials>(*state.materials);
    materials->inventory = std::move(inventory);
    state.materials = std::move(materials);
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
    requireSimulationCondition(failures, !accepts(changed, chronology::planetGenerationEnd),
                               "A closed step cannot retain partial surface changes");
    changed.appliedSurfaceMassCounts.clear();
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
    const std::size_t width = state.grid->totalCellCount;
    changed.appliedSurfaceMassCounts.resize(width);
    requireSimulationCondition(failures, !accepts(changed, state.clock), "Reject a missing plane of partial changes");
    changed = history;
    ++changed.appliedSurfaceMassCounts.front();
    --changed.appliedSurfaceMassCounts.back();
    requireSimulationCondition(failures, !accepts(changed, state.clock),
                               "Equal and opposite errors in different layers cannot cancel at the anchor");
    for (const auto offset : {std::size_t{0}, width}) {
        changed = history;
        auto plane = std::span(changed.appliedSurfaceMassCounts).subspan(offset, width);
        ++plane.front();
        requireSimulationCondition(failures, !accepts(changed, state.clock), "Reject a one-count leak at the anchor");
        plane.front() = std::numeric_limits<QuantityCount>::min();
        requireSimulationCondition(failures, !accepts(changed, state.clock), "Reject overflow recovering opening mass");
        plane.front() = std::numeric_limits<QuantityCount>::min() / 2;
        plane.back() = plane.front();
        requireSimulationCondition(failures, !accepts(changed, state.clock),
                                   "Reject overflow summing opening mass changes within a layer");
    }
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
    for (const auto offset : {std::size_t{0}, width}) {
        auto plane = std::span(changed.appliedSurfaceMassCounts).subspan(offset, width);
        ++plane.front();
        --plane.back();
        requireSimulationCondition(failures, !accepts(changed, {0.125}),
                                   "Even a balanced one-count exchange cannot precede assembly");
        --plane.front();
        ++plane.back();
    }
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
                               "A balanced transfer of one mass count cannot change deep stock masses");
}

void checkSurface(int& failures, const planet::PlanetState& state) {
    const auto& grid = *state.grid;
    auto inventory = *state.materials->inventory;
    auto history = state.thermal;
    const auto accepts = [&] {
        return planet::validatedPlanetProfile(inventory, state.clock, history).has_value();
    };
    auto& basal = inventory.basalDisplacementsMeters;
    basal.clear();
    requireSimulationCondition(failures, !accepts(), "An evolved flat base still needs one displacement per cell");
    basal.resize(grid.totalCellCount);
    basal.front() = std::nextafter(0., 1.);
    requireSimulationCondition(failures, !accepts(), "Reject a base displacement unsupported by the basal mass");
    basal.front() = 0.;
    auto& heights = inventory.surfaceDisplacementsMeters;
    heights.clear();
    requireSimulationCondition(failures, !accepts(), "An evolved flat surface still needs one height per cell");
    heights.resize(grid.totalCellCount);
    auto& portions = world::writableBlock(inventory, lastSilicate(grid)).portions;
    auto& donor = portions.back().balance;
    auto& receiver = portions.front().balance;
    const auto last = grid.totalCellCount - 1;
    const auto first = grid.totalCellCount - grid.panelWidth * grid.panelWidth;
    auto changes = std::span(history.appliedSurfaceMassCounts).last(grid.totalCellCount);
    const auto original = donor.mass;
    const auto transfer = original / 8;
    donor.mass -= transfer;
    receiver.mass += transfer;
    changes[first] = transfer;
    changes[last] = -transfer;
    // Derive a consistent pair of interfaces before corrupting individual
    // archive fields. The geometry law is tested separately.
    planet::SilicateColumnState columns;
    if (!planet::readSilicateColumns(state, columns)) {
        requireSimulationCondition(failures, false, "Cannot read the manufactured archive anchor");
        return;
    }
    auto upper = std::span(columns.massCounts).last(grid.totalCellCount);
    upper[first] = receiver.mass;
    upper[last] = donor.mass;
    if (!planet::restoreSurfaceColumns(*state.materials, columns)) {
        requireSimulationCondition(failures, false, "Cannot reconstruct the redistributed upper stock");
        return;
    }
    heights = columns.heightMeters;
    requireSimulationCondition(failures, accepts(), "Opposite surface changes with matching heights preserve mass");
    changes[first] = receiver.mass;
    changes[last] = -receiver.mass;
    requireSimulationCondition(failures, !accepts(), "A balanced partial change cannot hide a zero-mass opening stock");
    changes[first] = transfer;
    changes[last] = -transfer;
    ++receiver.mass;
    ++changes[first];
    requireSimulationCondition(failures, !accepts(), "Reject a single extra mass count below height precision");
    --receiver.mass;
    --changes[first];
    heights[first] = std::nextafter(heights[first], 0.);
    requireSimulationCondition(failures, !accepts(), "Reject a single rounding step in the surface displacement");
    heights = columns.heightMeters;
    ++donor.momentum.front();
    --receiver.momentum.front();
    requireSimulationCondition(failures, !accepts(), "Opposite momenta still violate the stationary stock model");
    donor.momentum = {};
    receiver.momentum = {};
    changes[first] = -(3 * (original / 4));
    changes[last] = -changes[first];
    requireSimulationCondition(failures, !accepts(), "Reject excessive thinning at the opening of a partial interval");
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
                                   thermal.appliedSurfaceMassCounts == state.thermal.appliedSurfaceMassCounts &&
                                   restored.planet.materials->inventory->basalDisplacementsMeters ==
                                       state.materials->inventory->basalDisplacementsMeters &&
                                   restored.planet.materials->inventory->surfaceDisplacementsMeters ==
                                       state.materials->inventory->surfaceDisplacementsMeters &&
                                   thermal.appliedEnergyCounts == state.thermal.appliedEnergyCounts,
                               "Both split clocks, large cancelling budgets and signed partial changes round-trip");
    const std::size_t width = state.grid->totalCellCount;
    for (const auto offset : {std::size_t{0}, width}) {
        invalid = state;
        auto plane = std::span(invalid.thermal.appliedSurfaceMassCounts).subspan(offset, width);
        ++plane.front();
        --plane.back();
        bool replayRejected = false;
        try {
            planet::saveCheckpoint(path, invalid, 4, 3, 1);
        } catch (const std::runtime_error& error) {
            replayRejected = std::string_view(error.what()).contains("Inconsistent mantle energy");
        }
        requireSimulationCondition(failures, replayRejected,
                                   "Partial replay must detect a balanced one-count change inside either layer");
    }
    const auto& inventory = *state.materials->inventory;
    auto continuation = world::loadInventory(path, inventory.definitions, 1).second;
    const auto rejectsChange = [&](std::size_t offset) {
        continuation.at(offset) ^= std::byte{1};
        world::saveInventory(path, inventory, continuation, 1);
        continuation.at(offset) ^= std::byte{1};
        try {
            static_cast<void>(planet::loadCheckpoint(path, 1));
        } catch (const std::runtime_error& error) {
            return std::string_view(error.what()).contains("Invalid checkpoint materials");
        }
        return false;
    };
    // Signed little-endian mass and energy changes are the final two vectors.
    const auto energyLength = sizeof(std::size_t) + thermal.appliedEnergyCounts.size() * sizeof(QuantityCount);
    requireSimulationCondition(failures, rejectsChange(continuation.size() - sizeof(QuantityCount)),
                               "Reject a checksummed archive with one altered anchor energy count");
    const auto lastMass = continuation.size() - energyLength - sizeof(QuantityCount);
    requireSimulationCondition(failures, rejectsChange(lastMass), "Reject a changed upper mass count in a valid file");
    requireSimulationCondition(failures, rejectsChange(lastMass - state.grid->totalCellCount * sizeof(QuantityCount)),
                               "Reject a changed basal mass count in a valid file");
}

void checkClosedSurface(int& failures, const std::filesystem::path& path, const planet::PlanetState& initial) {
    auto raised = *initial.materials->inventory;
    const std::size_t width = initial.grid->totalCellCount;
    raised.basalDisplacementsMeters.resize(width);
    requireSimulationCondition(failures, !planet::validatedInitialProfile(raised),
                               "Assembly requires the empty basal field even when all shifts would be zero");
    raised.basalDisplacementsMeters.clear();
    raised.surfaceDisplacementsMeters.resize(width);
    requireSimulationCondition(failures, !planet::validatedInitialProfile(raised),
                               "Assembly requires the empty surface field even when all shifts would be zero");
    const auto first = planet::advancePlanet(initial, planet::nextThermalAnchor({})).value();
    const auto second = planet::advancePlanet(first, planet::nextThermalAnchor(first.clock)).value();
    planet::saveCheckpoint(path, second, 3, 2, 1);
    const auto rejects = [&](const planet::PlanetState& state, auto edit, std::string_view reason) {
        auto candidate = state;
        auto materials = std::make_shared<planet::PlanetMaterials>(*state.materials);
        auto flow = std::make_shared<planet::MantleFlow>(*materials->mantleFlow);
        edit(*flow);
        materials->mantleFlow = std::move(flow);
        candidate.materials = std::move(materials);
        try {
            planet::saveCheckpoint(path, candidate, 4, 3, 1);
        } catch (const std::runtime_error& error) {
            return std::string_view(error.what()).contains(reason);
        }
        return false;
    };
    for (const auto offset : {std::size_t{0}, width}) {
        const auto exchange = [=](auto& interval) {
            auto plane = std::span(interval.closedIntervalSurfaceMassCounts).subspan(offset, width);
            ++plane.front();
            --plane.back();
        };
        requireSimulationCondition(failures, rejects(first, exchange, "Invalid closed surface masses"),
                                   "The first closed interval must open with each exact assembly mass");
        requireSimulationCondition(failures, rejects(second, exchange, "Inconsistent mantle energy"),
                                   "Replay detects a balanced one-count exchange inside either layer");
    }
    const auto truncate = [=](auto& interval) {
        interval.closedIntervalSurfaceMassCounts.resize(width);
    };
    requireSimulationCondition(failures, rejects(second, truncate, "Invalid closed surface masses"),
                               "Replay cannot invent a missing opening plane");
    const auto leak = [](auto& interval) {
        ++interval.closedIntervalSurfaceMassCounts.front();
        --interval.closedIntervalSurfaceMassCounts.back();
    };
    requireSimulationCondition(failures, rejects(second, leak, "Invalid closed surface masses"),
                               "Each layer must conserve mass even if their combined total is unchanged");
    const auto alterBoundary = [](auto& interval) {
        auto changed = std::make_shared<planet::PlateSurvey>(*interval.plateSurvey);
        changed->interfaces.front().motion.slidingMetersPerSecond += 1.;
        interval.plateSurvey = std::move(changed);
    };
    requireSimulationCondition(failures, rejects(second, alterBoundary, "Mismatched mantle interval"),
                               "Reject a changed plate boundary rate without a change of material");
    const auto alterTransfer = [](auto& interval) {
        interval.surfaceTransfers.push_back(1);
    };
    requireSimulationCondition(failures, rejects(second, alterTransfer, "Mismatched mantle interval"),
                               "Reject an extra reported surface transfer even with an unchanged inventory");
    const auto alterBasalTransfer = [](auto& interval) {
        ++interval.basalTransfers.at(0);
    };
    requireSimulationCondition(failures, rejects(second, alterBasalTransfer, "Mismatched mantle interval"),
                               "Reject one changed basal transfer with an unchanged inventory");
    const auto alterSheetTransfer = [](auto& interval) {
        ++interval.sheetTransfers.at(0);
    };
    requireSimulationCondition(failures, rejects(second, alterSheetTransfer, "Mismatched mantle interval"),
                               "Reject one spurious sheet count even with both lateral budgets intact");
    const auto alterSupport = [](auto& interval) {
        interval.openingDynamicSupportMeters.at(0) += 1.;
    };
    requireSimulationCondition(failures, rejects(second, alterSupport, "Mismatched mantle interval"),
                               "Reject a changed dynamic load with unchanged boundary positions");
    const auto alterUpperSupport = [](auto& interval) {
        interval.openingUpperSupportMeters.at(0) += 1.;
    };
    requireSimulationCondition(failures, rejects(second, alterUpperSupport, "Mismatched mantle interval"),
                               "Reject a changed upper support even with unchanged total support");
    const auto alterOpening = [](auto& interval) {
        interval.openingBasalDisplacementsMeters.at(0) += 1.;
    };
    requireSimulationCondition(failures, rejects(second, alterOpening, "Mismatched mantle interval"),
                               "Reject a displaced opening base with unchanged masses");
    const auto saved = planet::loadCheckpoint(path, 1);
    const auto& replay = *saved.planet.materials->mantleFlow;
    const auto& expected = *second.materials->mantleFlow;
    requireSimulationCondition(
        failures,
        saved.revision == 3 && saved.planet.thermal.appliedSurfaceMassCounts.empty() &&
            replay.closedIntervalSurfaceMassCounts.size() == 2 * initial.grid->totalCellCount &&
            replay.closedIntervalSurfaceMassCounts == expected.closedIntervalSurfaceMassCounts &&
            replay.openingBasalDisplacementsMeters == first.materials->inventory->basalDisplacementsMeters &&
            replay.openingHeightsMeters == first.materials->inventory->surfaceDisplacementsMeters &&
            replay.openingDynamicSupportMeters == expected.openingDynamicSupportMeters &&
            replay.openingUpperSupportMeters == expected.openingUpperSupportMeters &&
            replay.sheetTransfers == expected.sheetTransfers && replay.basalTransfers == expected.basalTransfers &&
            replay.transfers == expected.transfers && replay.surfaceTransfers == expected.surfaceTransfers &&
            replay.plateSurvey && expected.plateSurvey && *replay.plateSurvey == *expected.plateSurvey &&
            *replay.loopRatesCubicMetersPerSecond == *expected.loopRatesCubicMetersPerSecond,
        "Cold replay reproduces the opening surface, individual transfers and loop rates");
}

} // namespace

int runThermalArchiveTests() {
    int failures = 0;
    const auto state = makeArchiveFixture();
    checkHistory(failures, state);
    checkPortions(failures, state);
    checkSurface(failures, state);
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    directory /= ".out/simulation";
    std::filesystem::create_directories(directory);
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = directory / ("thermal-" + std::to_string(stamp) + ".world");
    auto anchor = planet::initializePlanet({.seed = 42}).value();
    checkClosedSurface(failures, path, anchor);
    // Retain a large common offset in both budgets and advance from the
    // manufactured anchor so the last interval can also be replayed.
    auto materials = std::make_shared<planet::PlanetMaterials>(*anchor.materials);
    auto inventory = std::make_shared<world::MaterialInventory>(*materials->inventory);
    inventory->basalDisplacementsMeters.resize(anchor.grid->totalCellCount);
    inventory->surfaceDisplacementsMeters.resize(anchor.grid->totalCellCount);
    materials->inventory = std::move(inventory);
    anchor.materials = std::move(materials);
    anchor.clock = chronology::planetGenerationEnd;
    anchor.thermal.anchor = state.thermal.anchor;
    constexpr QuantityCount common = world::UnsignedCount{1} << 110u;
    anchor.thermal.anchorBudget = {{common, 2}, {common, 2}, {}};
    anchor.thermal.budget = anchor.thermal.anchorBudget;
    setLiquidBoundary(anchor);
    auto advanced = planet::advancePlanet(anchor, state.clock).value();
    advanced.incidentSolarEnergy.reset();
    checkThermalArchive(failures, path, advanced);
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
