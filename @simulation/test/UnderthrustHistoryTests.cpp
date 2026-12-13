#include "LiquidBoundary.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "thermal-evolution/fn/EvolveHeat.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {

planet::PlanetState advanceHeat(const planet::PlanetState& source, time::SimulationClock target) {
    planet::PlanetState result;
    result.grid = source.grid;
    result.clock = target;
    if (!planet::evolveHeat(source, result, planet::planetOrbit(), nullptr)) {
        throw std::runtime_error("Cannot evolve the underthrust history fixture");
    }
    return result;
}

void setPortions(planet::PlanetState& state, std::vector<world::Underthrust> portions) {
    auto materials = std::make_shared<planet::PlanetMaterials>(*state.materials);
    auto inventory = std::make_shared<world::MaterialInventory>(*materials->inventory);
    inventory->underthrusts = std::move(portions);
    materials->inventory = std::move(inventory);
    state.materials = std::move(materials);
}

} // namespace

int runUnderthrustHistoryTests() {
    int failures{};
    planet::PlanetState hot;
    hot.grid = world::buildWorldGrid(10, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto inventory = planet::makeInitialInventory(hot.grid, std::nullopt).value();
    auto profile = planet::deriveHydrostaticProfile(inventory);
    hot.materials = planet::buildPlanetMaterials(std::move(inventory), std::move(profile));
    if (!hot.materials) {
        throw std::runtime_error("Missing mantle network");
    }
    hot.clock = hot.thermal.anchor = {0x1p40};
    setLiquidBoundary(hot);
    auto boundary = advanceHeat(hot, planet::nextThermalAnchor(hot.clock));

    // Mark existing cold rock, including one count below binary64 precision.
    const auto& edge = boundary.materials->network->edges.front();
    const std::vector<world::Underthrust> opening{{.hostCellIndex = edge.first,
                                                   .hostSide = edge.firstSide,
                                                   .sourceCellIndex = edge.second,
                                                   .massCounts = world::makeBalance(1.e15, 0.).value().mass + 1,
                                                   .footprintSquareMeters = 1.e9,
                                                   .normalForceNewtons = 1.e15}};
    setPortions(boundary, opening);
    auto partial = advanceHeat(boundary, time::advanceSimulationClock(boundary.clock, 0.125));
    requireSimulationCondition(failures, partial.materials->mantleFlow->openingUnderthrusts == opening,
                               "A closed boundary supplies the next opening from its inventory");

    // Remove only the tentative observation to distinguish it from the frozen input.
    setPortions(partial, {});
    const auto secondPulse = time::advanceSimulationClock(boundary.clock, 0.25);
    const auto sampled = advanceHeat(partial, secondPulse);
    const auto uninterrupted = advanceHeat(boundary, secondPulse);
    requireSimulationCondition(
        failures,
        sampled.materials->mantleFlow->openingUnderthrusts == opening &&
            !sampled.materials->inventory->underthrusts.empty() &&
            sampled.materials->inventory->underthrusts == uninterrupted.materials->inventory->underthrusts &&
            sampled.thermal.appliedSurfaceMassCounts == uninterrupted.thermal.appliedSurfaceMassCounts &&
            sampled.thermal.appliedEnergyCounts == uninterrupted.thermal.appliedEnergyCounts,
        "A second pulse publishes the recomputed portions together with the same mass and energy deltas");

    const auto end = planet::nextThermalAnchor(boundary.clock);
    const auto direct = advanceHeat(boundary, end);
    const auto resumed = advanceHeat(partial, end);
    requireSimulationCondition(
        failures,
        direct.materials->mantleFlow->openingUnderthrusts == opening &&
            resumed.materials->mantleFlow->openingUnderthrusts == opening &&
            resumed.materials->inventory->underthrusts == direct.materials->inventory->underthrusts &&
            resumed.materials->mantleFlow->transfers == direct.materials->mantleFlow->transfers &&
            resumed.materials->mantleFlow->thrustTransfers == direct.materials->mantleFlow->thrustTransfers &&
            resumed.thermal.budget == direct.thermal.budget,
        "Replay replaces the observation from the same opening, including exact transfers");
    const auto later = time::advanceSimulationClock(end, 0.125);
    const auto jumped = advanceHeat(partial, later);
    const auto continued = advanceHeat(resumed, later);
    requireSimulationCondition(
        failures,
        jumped.materials->mantleFlow->openingUnderthrusts == direct.materials->inventory->underthrusts &&
            continued.materials->mantleFlow->openingUnderthrusts == direct.materials->inventory->underthrusts &&
            jumped.materials->inventory->underthrusts == continued.materials->inventory->underthrusts &&
            partial.materials->inventory->underthrusts.empty() &&
            boundary.materials->inventory->underthrusts == opening,
        "Intermediate intervals carry the working portions without changing earlier snapshots");

    auto materials = std::make_shared<planet::PlanetMaterials>(*partial.materials);
    auto stale = std::make_shared<planet::MantleFlow>(*materials->mantleFlow);
    stale->start = hot.clock;
    materials->mantleFlow = std::move(stale);
    partial.materials = std::move(materials);
    planet::PlanetState rejected;
    rejected.clock = end;
    requireSimulationCondition(
        failures, !planet::evolveHeat(partial, rejected, planet::planetOrbit(), nullptr) && !rejected.materials,
        "A partial interval cannot use opening portions from another interval");
    auto narrow = boundary;
    auto oversized = opening;
    oversized.front().footprintSquareMeters = 1.;
    setPortions(narrow, oversized);
    planet::PlanetState overflow;
    overflow.grid = boundary.grid;
    overflow.clock = secondPulse;
    requireSimulationCondition(
        failures, !planet::evolveHeat(narrow, overflow, planet::planetOrbit(), nullptr) && !overflow.materials,
        "A one-square-metre footprint cannot hold 10^15 kg above the moving base");
    return failures;
}

} // namespace derivean::simulation::test
