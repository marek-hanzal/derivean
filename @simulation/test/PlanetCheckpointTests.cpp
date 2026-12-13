#include "SimulationTestSupport.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "planet/fn/PlanetState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"

#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>

namespace derivean::simulation::test {
namespace {

void checkContinuation(int& failures, const std::filesystem::path& path, const planet::PlanetState& start) {
    const auto middle = planet::advancePlanet(start, time::advanceSimulationClock(start.clock, 0.125)).value();
    const auto stored = planet::saveCheckpoint(path, middle, 3, 2, 1);
    requireSimulationCondition(failures, stored->grid == middle.grid && world::blockResidency(*stored).stored == 0,
                               "Checkpoint publication keeps the grid and allocates no empty material blocks");
    const auto checkpoint = planet::loadCheckpoint(path, 1);
    const auto& restored = checkpoint.planet;
    requireSimulationCondition(failures,
                               checkpoint.revision == 3 && checkpoint.completedTicks == 2 &&
                                   restored.configuration.seed == start.configuration.seed &&
                                   restored.grid == restored.materials->inventory->grid &&
                                   restored.grid != start.grid &&
                                   restored.grid->sphericalRadiiMeters == start.grid->sphericalRadiiMeters &&
                                   restored.grid->cellAreasSquareMeters == start.grid->cellAreasSquareMeters &&
                                   restored.clock.epochSeconds == middle.clock.epochSeconds &&
                                   restored.clock.localSeconds == middle.clock.localSeconds,
                               "Cold load restores run identity, both clock components and one shared grid");
    requireSimulationCondition(
        failures,
        restored.incidentSolarEnergy && middle.incidentSolarEnergy &&
            restored.incidentSolarEnergy->durationSeconds == 0.125 &&
            restored.incidentSolarEnergy->joulesPerSquareMeter == middle.incidentSolarEnergy->joulesPerSquareMeter &&
            restored.incidentSolarIrradianceWattsPerSquareMeter == middle.incidentSolarIrradianceWattsPerSquareMeter,
        "Preserve the measured interval and reconstruct the instantaneous sunlight");
    const auto target = time::advanceSimulationClock(start.clock, 0.25);
    const auto direct = planet::advancePlanet(start, target).value();
    const auto divided = planet::advancePlanet(middle, target).value();
    const auto continued = planet::advancePlanet(restored, target).value();
    for (const auto* result : {&divided, &continued}) {
        requireSimulationCondition(failures,
                                   time::areSimulationClocksEqual(result->clock, direct.clock) &&
                                       result->astronomy.planet.wrappedSpinPhaseRadians ==
                                           direct.astronomy.planet.wrappedSpinPhaseRadians &&
                                       result->incidentSolarIrradianceWattsPerSquareMeter ==
                                           direct.incidentSolarIrradianceWattsPerSquareMeter &&
                                       result->incidentSolarEnergy && direct.incidentSolarEnergy &&
                                       result->incidentSolarEnergy->durationSeconds == 0.125 &&
                                       direct.incidentSolarEnergy->durationSeconds == 0.25,
                                   "A stop or cold load changes only the last interval at the same endpoint");
    }
}

void checkRejection(int& failures, const std::filesystem::path& path, const planet::PlanetState& start) {
    auto invalid = start;
    invalid.materials.reset();
    bool rejected = false;
    try {
        planet::saveCheckpoint(path, invalid, 4, 3);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    requireSimulationCondition(failures, rejected && planet::loadCheckpoint(path, 1).revision == 3,
                               "An invalid candidate cannot replace the last confirmed checkpoint");

    // Write a checksummed world with the old continuation tag. The version must be
    // rejected before attempting to interpret any fields using the current layout.
    world::archive::Encoder previous;
    previous(std::uint32_t{8});
    world::saveInventory(path, *start.materials->inventory, previous.bytes);
    bool incompatible = false;
    try {
        static_cast<void>(planet::loadCheckpoint(path, 1));
    } catch (const std::runtime_error& error) {
        incompatible = std::string_view(error.what()).contains("Unsupported planetary checkpoint version");
    }
    requireSimulationCondition(failures, incompatible, "Reject an incompatible planetary version explicitly");
}

} // namespace

int runPlanetCheckpointTests() {
    int failures = 0;
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    directory /= ".out/simulation";
    std::filesystem::create_directories(directory);
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = directory / ("planet-" + std::to_string(stamp) + ".world");
    auto start = planet::initializePlanet({.seed = 47}).value();
    start.clock = chronology::planetGenerationEnd;
    if (!planet::evaluatePlanet(start)) {
        requireSimulationCondition(failures, false, "Cannot prepare the live clock fixture");
        return failures;
    }
    checkContinuation(failures, path, start);
    checkRejection(failures, path, start);
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
