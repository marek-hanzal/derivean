#include "SimulationTestSupport.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet/fn/PlanetState.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"

#include <chrono>
#include <filesystem>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

bool equalFlow(const planet::PlanetState& first, const planet::PlanetState& second) {
    const auto& left = first.materials->mantleFlow;
    const auto& right = second.materials->mantleFlow;
    return left && right && time::areSimulationClocksEqual(left->start, right->start) &&
           left->durationSeconds == right->durationSeconds && left->outwardHeatCounts == right->outwardHeatCounts &&
           *left->responses == *right->responses && *left->motions == *right->motions &&
           left->closedIntervalInputCounts == right->closedIntervalInputCounts &&
           *left->conductanceWattsPerKelvin == *right->conductanceWattsPerKelvin;
}

} // namespace

int runMantleHistoryTests() {
    int failures{};
    const auto initial = planet::initializePlanet({.seed = 42}).value();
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
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = directory / ".out/simulation" / ("mantle-" + std::to_string(stamp) + ".world");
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
