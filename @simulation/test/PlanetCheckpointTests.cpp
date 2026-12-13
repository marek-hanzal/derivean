// 308 lines. The same one-plane cold checkpoint verifies identity, continuation and rejection before publication.
#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet/fn/PlanetState.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::simulation::test {
namespace {

bool sameHistory(const planet::ThermalHistory& first, const planet::ThermalHistory& second) {
    return first.budget == second.budget && first.anchor.epochSeconds == second.anchor.epochSeconds &&
           first.anchor.localSeconds == second.anchor.localSeconds && first.anchorBudget == second.anchorBudget &&
           first.appliedEnergyCounts == second.appliedEnergyCounts &&
           first.appliedSurfaceMassCounts == second.appliedSurfaceMassCounts;
}

bool sameMaterialPlanes(const world::MaterialInventory& first, const world::MaterialInventory& second) {
    if (first.basalDisplacementsMeters != second.basalDisplacementsMeters ||
        first.surfaceDisplacementsMeters != second.surfaceDisplacementsMeters) {
        return false;
    }
    world::archive::Encoder before;
    world::archive::Encoder after;
    for (std::uint32_t block = 0; block <= world::centerBlock; ++block) {
        for (std::uint32_t plane = 0; plane < world::intervalCount(*first.grid, block, 2); ++plane) {
            const auto left = world::readBlock(first, block, plane);
            const auto right = world::readBlock(second, block, plane);
            if (!left || !right) {
                return false;
            }
            before.bytes.clear();
            after.bytes.clear();
            before(*left);
            after(*right);
            if (before.bytes != after.bytes) {
                return false;
            }
        }
    }
    return true;
}

void checkContinuation(int& failures, const std::filesystem::path& path, const planet::PlanetState& start) {
    // Both endpoints have a nonzero low term smaller than a binary64 unit of the high term.
    const auto middle = planet::advancePlanet(start, {0.125, 0x1p-60}).value();
    const auto stored = planet::saveCheckpoint(path, middle, 3, 2, 1);
    const auto saved = world::blockResidency(*stored);
    requireSimulationCondition(failures,
                               stored->grid == middle.grid &&
                                   saved.stored == world::blockResidency(*middle.materials->inventory).modified &&
                                   saved.stored > 0 && saved.modified == 0 && saved.cached == 0,
                               "Checkpoint publication stores every plane and keeps the grid");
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
    const auto& inventory = *restored.materials->inventory;
    const auto cold = world::blockResidency(inventory);
    requireSimulationCondition(failures, cold.reads == cold.stored + 6 * 4 && cold.cached == 1 && cold.capacity == 1,
                               "Validation and hydrostatics share one scan, flow replay reads only 24 silicate planes");
    requireSimulationCondition(failures, sameMaterialPlanes(*middle.materials->inventory, inventory),
                               "Restoration preserves every portion, identity and balance bit");
    requireSimulationCondition(failures,
                               !middle.thermal.appliedEnergyCounts.empty() &&
                                   middle.thermal.appliedSurfaceMassCounts.size() == 2 * middle.grid->totalCellCount &&
                                   restored.materials->mantleFlow->closedIntervalSurfaceMassCounts.empty() &&
                                   middle.thermal.budget != planet::ThermalBudget{} &&
                                   sameHistory(middle.thermal, restored.thermal),
                               "A real unfinished thermal step keeps its exact anchor, transfers and budgets");
    world::evictStoredBlocks(inventory);
    for (const double depthMeters : {6'371'000., 3'000'000., 2'000'000., 800'000., 200'000., 750., -0.01}) {
        const auto sample =
            world::sampleVolume(*restored.grid, {}, restored.grid->cellDirections.at(2681), depthMeters).value();
        const auto before = world::materialAt(*middle.materials->inventory, sample.address);
        const auto after = world::materialAt(inventory, sample.address);
        requireSimulationCondition(
            failures,
            before.state == after.state && before.portions.size() == after.portions.size() &&
                (before.portions.empty() ||
                 (world::definitionAt(before, 0).identity == world::definitionAt(after, 0).identity &&
                  before.portions.front().balance == after.portions.front().balance &&
                  before.portions.front().identifier == after.portions.front().identifier)),
            "Eviction preserves the exact central, transition, silicate and empty profiles");
    }
    const auto blocks = world::blockResidency(inventory);
    requireSimulationCondition(failures,
                               blocks.stored == saved.stored && blocks.modified == 0 && blocks.cached == 1 &&
                                   blocks.capacity == 1 && blocks.evictions >= 3,
                               "Restoration honours the one-plane cache");
    const auto& originalProfile = start.materials->hydrostaticProfile;
    const auto& restoredProfile = restored.materials->hydrostaticProfile;
    requireSimulationCondition(failures, originalProfile && restoredProfile && originalProfile != restoredProfile,
                               "A cold load rebuilds its own hydrostatic reference");
    if (originalProfile && restoredProfile) {
        for (const double radiusMeters : {0., 1'000'000., 3'480'000., 6'371'000., 7'000'000.}) {
            const auto before = planet::sampleHydrostaticProfile(*originalProfile, radiusMeters);
            const auto after = planet::sampleHydrostaticProfile(*restoredProfile, radiusMeters);
            const auto description = "Restored mass, gravity, pressure and density at radius " +
                                     std::to_string(radiusMeters) + " m agree exactly";
            requireSimulationCondition(
                failures,
                before && after && before->enclosedMassKilograms == after->enclosedMassKilograms &&
                    before->gravityMetersPerSecondSquared == after->gravityMetersPerSecondSquared &&
                    before->pressurePascals == after->pressurePascals &&
                    before->referenceDensityKilogramsPerCubicMeter == after->referenceDensityKilogramsPerCubicMeter,
                description.c_str());
        }
    }
    requireSimulationCondition(failures, world::blockResidency(inventory).reads == blocks.reads,
                               "Hydrostatic queries need no additional plane reads");
    constexpr time::SimulationClock target{0.25, 0x1p-60};
    const auto direct = planet::advancePlanet(start, target).value();
    const auto divided = planet::advancePlanet(middle, target).value();
    const auto continued = planet::advancePlanet(restored, target).value();
    requireSimulationCondition(failures,
                               continued.grid == restored.grid && continued.materials != restored.materials &&
                                   continued.materials->inventory != restored.materials->inventory &&
                                   continued.materials->hydrostaticProfile == restoredProfile,
                               "Continuation publishes a new immutable inventory with the restored grid and profile");
    for (const auto* result : {&divided, &continued}) {
        requireSimulationCondition(failures,
                                   sameHistory(direct.thermal, result->thermal) &&
                                       sameMaterialPlanes(*direct.materials->inventory, *result->materials->inventory),
                                   "Direct, paused and resumed endpoints agree on every balance and thermal count");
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
    const auto boundary = planet::nextThermalAnchor(middle.thermal.anchor);
    const auto uninterrupted = planet::advancePlanet(start, boundary).value();
    const auto completed = planet::advancePlanet(restored, boundary).value();
    requireSimulationCondition(
        failures,
        time::areSimulationClocksEqual(completed.thermal.anchor, boundary) &&
            completed.thermal.appliedEnergyCounts.empty() && !completed.incidentSolarEnergy &&
            sameHistory(uninterrupted.thermal, completed.thermal) &&
            sameMaterialPlanes(*uninterrupted.materials->inventory, *completed.materials->inventory),
        "Completing the saved partial step once matches uninterrupted evolution");
}

void checkMovingLayers(int& failures, const std::filesystem::path& path, const planet::PlanetState& start) {
    // Let the free surface load the base before interrupting an interval.
    const auto anchor = planet::nextThermalAnchor(planet::nextThermalAnchor({}));
    const auto end = planet::nextThermalAnchor(anchor);
    const auto middle =
        time::advanceSimulationClock(anchor, time::computeSimulationClockDifferenceSeconds(end, anchor) / 2.);
    const auto paused = planet::advancePlanet(start, middle).value();
    planet::saveCheckpoint(path, paused, 2, 1, 1);
    const auto restored = planet::loadCheckpoint(path, 1).planet;
    const auto& flow = *restored.materials->mantleFlow;
    const auto& edges = restored.materials->network->edges;
    const auto width = start.grid->totalCellCount;
    const auto matchesTransfers = [&](std::span<const world::QuantityCount> transfers, std::size_t offset) {
        if (transfers.size() != edges.size() || restored.thermal.appliedSurfaceMassCounts.size() != 2 * width) {
            return false;
        }
        // Every closed circulation loop cancels at each corner. Only the
        // accepted lateral contribution changes the mass of a stock.
        std::vector<world::QuantityCount> changes(width);
        for (std::size_t edge = 0; edge < edges.size(); ++edge) {
            changes[edges[edge].first] -= transfers[edge];
            changes[edges[edge].second] += transfers[edge];
        }
        return std::ranges::equal(changes, std::span(restored.thermal.appliedSurfaceMassCounts).subspan(offset, width));
    };
    requireSimulationCondition(
        failures,
        matchesTransfers(flow.basalTransfers, 0) && matchesTransfers(flow.surfaceTransfers, width) &&
            sameHistory(paused.thermal, restored.thermal) &&
            flow.openingDynamicSupportMeters == paused.materials->mantleFlow->openingDynamicSupportMeters &&
            flow.openingUpperSupportMeters == paused.materials->mantleFlow->openingUpperSupportMeters &&
            flow.openingBasalDisplacementsMeters == paused.materials->mantleFlow->openingBasalDisplacementsMeters &&
            flow.openingHeightsMeters == paused.materials->mantleFlow->openingHeightsMeters,
        "Each partial mass change matches the signed transfers on that layer after cold replay");
    const auto direct = planet::advancePlanet(start, end).value();
    const auto resumed = planet::advancePlanet(restored, end).value();
    requireSimulationCondition(failures,
                               sameHistory(direct.thermal, resumed.thermal) &&
                                   sameMaterialPlanes(*direct.materials->inventory, *resumed.materials->inventory) &&
                                   direct.materials->mantleFlow->closedIntervalSurfaceMassCounts ==
                                       resumed.materials->mantleFlow->closedIntervalSurfaceMassCounts,
                               "Resuming a later open interval reproduces both opening planes and all final stocks");
}

void checkRejection(int& failures, const std::filesystem::path& path, const planet::PlanetState& start) {
    planet::saveCheckpoint(path, start, 1, 0, 1);
    const auto initial = planet::loadCheckpoint(path, 1).planet;
    requireSimulationCondition(failures,
                               !initial.materials->mantleFlow && initial.thermal.appliedSurfaceMassCounts.empty() &&
                                   initial.materials->inventory->basalDisplacementsMeters.empty() &&
                                   initial.materials->inventory->surfaceDisplacementsMeters.empty(),
                               "A cold start has neither an interval nor displaced boundaries");
    const auto rejectsSave = [&](const planet::PlanetState& candidate, std::string_view reason) {
        try {
            planet::saveCheckpoint(path, candidate, 4, 3, 1);
        } catch (const std::runtime_error& error) {
            return std::string_view(error.what()).contains(reason);
        }
        return false;
    };
    auto invalid = start;
    invalid.materials.reset();
    requireSimulationCondition(failures, rejectsSave(invalid, "Inconsistent checkpoint grid"),
                               "An invalid candidate cannot replace the last confirmed checkpoint");

    auto stale = std::make_shared<planet::HydrostaticProfile>(*start.materials->hydrostaticProfile);
    stale->shells.front().outerPressurePascals += 1.;
    invalid.materials = std::make_shared<const planet::PlanetMaterials>(start.materials->inventory, stale);
    requireSimulationCondition(failures, rejectsSave(invalid, "Inconsistent hydrostatic reference"),
                               "A one-pascal error in a detached profile cannot replace the confirmed checkpoint");

    // A well-formed inventory can still be inconsistent with the static scenario.
    // Use a single energy count, far below the projection precision of this cell.
    auto changed = std::make_shared<world::MaterialInventory>(*start.materials->inventory);
    auto& block = world::writableBlock(*changed, {world::centerBlock, {0, 0, 0}});
    ++block.portions.front().balance.internalEnergy;
    invalid.materials = std::make_shared<const planet::PlanetMaterials>(changed, start.materials->hydrostaticProfile);
    requireSimulationCondition(
        failures, rejectsSave(invalid, "Invalid checkpoint materials") && planet::loadCheckpoint(path, 1).revision == 1,
        "Rejected candidates leave the original static planet intact");
    auto continuation = world::loadInventory(path, changed->definitions, 1).second;
    world::saveInventory(path, *changed, continuation);
    bool mismatched = false;
    try {
        static_cast<void>(planet::loadCheckpoint(path, 1));
    } catch (const std::runtime_error& error) {
        mismatched = std::string_view(error.what()).contains("Invalid checkpoint materials");
    }
    requireSimulationCondition(failures, mismatched, "Reject a checksummed checkpoint with one extra energy count");

    // Write a checksummed world with the old continuation tag. The version must be
    // rejected before attempting to interpret any fields using the current layout.
    world::archive::Decoder decoder{continuation};
    std::uint32_t version{};
    decoder(version);
    requireSimulationCondition(failures, version == 17, "The two-plane continuation requires physics version 17");
    continuation.at(0) = std::byte{16};
    world::saveInventory(path, *start.materials->inventory, continuation);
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
    const auto start = planet::initializePlanet({.seed = 47}).value();
    checkRejection(failures, path, start);
    std::filesystem::remove(path);
    checkContinuation(failures, path, start);
    checkMovingLayers(failures, path, start);
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
