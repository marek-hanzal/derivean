#include "LiquidBoundary.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "planet/fn/PlanetState.hpp"
#include "terrain-rift/fn/ResolveRift.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>

namespace derivean::simulation::test {
namespace {

// The original bare-rock control at 698 is now filled by lava. Keep both
// that filled point and a separate isolated, still mobile roof at 821.
constexpr std::uint32_t markerIndex = 821;

planet::PlanetState cooledBoundary() {
    // Only the reference grid can be checkpointed. Start hot at a long
    // interval boundary so cooling forms a sheet in a single calculation.
    auto hot = planet::initializePlanet({.seed = 42}).value();
    hot.clock = hot.thermal.anchor = {0x1p40};
    setLiquidBoundary(hot);
    if (!planet::evaluatePlanet(hot)) {
        throw std::runtime_error("Cannot prepare the terrain replay boundary");
    }
    return planet::advancePlanet(hot, planet::nextThermalAnchor(hot.clock)).value();
}

// This isolated trace stays inside its cell. Rebuild just its profile from the
// accepted contact and stock interfaces, without reading the published terrain.
std::shared_ptr<const world::Terrain> referenceTerrain(const planet::PlanetState& state) {
    const auto& grid = *state.grid;
    const auto& marker = state.materials->mantleFlow->faults->markers.at(markerIndex);
    const auto& inventory = *state.materials->inventory;
    const auto cell = world::locateSurfaceCell(grid, marker.direction);
    const auto& radii = grid.sphericalRadiiMeters;
    const double thicknessMeters =
        world::equivalentHeightMeters(grid.planetRadiusMeters, inventory.surfaceDisplacementsMeters.at(cell)) -
        world::equivalentHeightMeters(grid.planetRadiusMeters,
                                      inventory.basalDisplacementsMeters.at(cell) -
                                          (grid.planetRadiusMeters - radii.at(radii.size() - 3)));
    const auto profile = planet::resolveRift(marker, markerIndex, grid.planetRadiusMeters, thicknessMeters);
    if (!profile || profile->halfLengthMeters == 0.) {
        throw std::runtime_error("Seed 42 marker 821 must have a resolved closing profile");
    }
    auto terrain = world::buildTerrain(grid, inventory.surfaceDisplacementsMeters, {*profile});
    if (!terrain || terrain->indices.size() != 1) {
        throw std::runtime_error("Seed 42 marker 821 must fit inside a single owner");
    }
    return terrain;
}

bool sameProfile(const world::TerrainRift& first, const world::TerrainRift& second) {
    return first.frame.axes == second.frame.axes && first.frame.originMeters == second.frame.originMeters &&
           first.halfLengthMeters == second.halfLengthMeters && first.halfMouthMeters == second.halfMouthMeters &&
           first.halfBaseMeters == second.halfBaseMeters && first.overlapMeters == second.overlapMeters &&
           first.halfStepMeters == second.halfStepMeters && first.flankWidthMeters == second.flankWidthMeters &&
           first.tipLengthMeters == second.tipLengthMeters;
}

void checkPublished(int& failures, const world::MaterialInventory& inventory, world::Vector3Double direction,
                    const world::Terrain& reference, const char* stage) {
    const auto& terrain = inventory.terrain;
    if (!terrain) {
        requireSimulationCondition(failures, false, (std::string(stage) + " missing terrain").c_str());
        return;
    }
    const auto found = std::ranges::find(terrain->rifts, markerIndex, &world::TerrainRift::markerIndex);
    requireSimulationCondition(failures, found != terrain->rifts.end() && sameProfile(*found, reference.rifts.front()),
                               (std::string(stage) + " carries the closing frame and complete profile of 821").c_str());
    const auto expected = world::terrainColumn(reference, direction);
    const auto actual = world::terrainColumn(*terrain, direction);
    char description[384];
    std::snprintf(description, sizeof(description),
                  "%s marker 821, exact floor/ceiling/top in m, expected %.17g/%.17g/%.17g, actual %.17g/%.17g/%.17g",
                  stage, expected.floorHeightMeters, expected.ceilingHeightMeters, expected.surfaceHeightMeters,
                  actual.floorHeightMeters, actual.ceilingHeightMeters, actual.surfaceHeightMeters);
    requireSimulationCondition(failures,
                               world::hasTerrainGap(expected) && actual.faultMarkerIndex == markerIndex &&
                                   actual.floorHeightMeters == expected.floorHeightMeters &&
                                   actual.ceilingHeightMeters == expected.ceilingHeightMeters &&
                                   actual.surfaceHeightMeters == expected.surfaceHeightMeters,
                               description);
}

} // namespace

int runTerrainReplayTests() {
    int failures{};
    const auto start = cooledBoundary();
    const auto middle = time::advanceSimulationClock(start.clock, planet::thermalIntervalSeconds(start.clock) / 2.);
    const auto end = planet::nextThermalAnchor(start.clock);
    const auto partial = planet::advancePlanet(start, middle).value();
    const auto& marker = partial.materials->mantleFlow->faults->markers.at(markerIndex);
    // Two metres along the partial contact normal samples the roof in both
    // states. Keep this direction fixed as the marker moves during replay.
    const auto direction = world::normalizeVector(world::addVectors(
        world::scaleVector(marker.direction, start.grid->planetRadiusMeters), world::scaleVector(marker.normal, 2.)));
    const auto& filled = partial.materials->mantleFlow->faults->markers.at(698);
    const auto filledDirection = world::normalizeVector(world::addVectors(
        world::scaleVector(filled.direction, start.grid->planetRadiusMeters), world::scaleVector(filled.normal, 2.)));
    const auto filledPoint = world::scaleVector(filledDirection, start.grid->planetRadiusMeters + 8.);
    const auto filledProfile = [&](const world::MaterialInventory& inventory) {
        const auto& rifts = inventory.terrain->rifts;
        const auto profile = std::ranges::find(rifts, 698U, &world::TerrainRift::markerIndex);
        const auto section = world::terrainColumn(*inventory.terrain, filledDirection);
        return profile != rifts.end() && profile->lava.fillMeters > 0. && !world::hasTerrainGap(section) &&
               section.faultMarkerIndex == 698 &&
               world::materialAtPoint(inventory, filledPoint).state == world::MaterialState::Single;
    };
    requireSimulationCondition(failures, filledProfile(*partial.materials->inventory),
                               "Lava fills the original 698 side gap at +8 m");
    const auto partialReference = referenceTerrain(partial);
    checkPublished(failures, *partial.materials->inventory, direction, *partialReference, "Partial tick");

    const auto point = world::scaleVector(direction, start.grid->planetRadiusMeters - 6.);
    std::shared_ptr<const world::Terrain> finalReference;
    world::MaterialRegion finalRock;
    {
        const auto direct = planet::advancePlanet(start, end).value();
        finalReference = referenceTerrain(direct);
        finalRock = world::materialAtPoint(*direct.materials->inventory, point);
        checkPublished(failures, *direct.materials->inventory, direction, *finalReference, "Direct");
        requireSimulationCondition(
            failures, marker.direction != direct.materials->mantleFlow->faults->markers.at(markerIndex).direction,
            "Marker 821 moves between the partial and final states");
    }
    {
        const auto continued = planet::advancePlanet(partial, end).value();
        checkPublished(failures, *continued.materials->inventory, direction, *finalReference, "Continued");
    }

    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = directory / ".out/simulation" / ("terrain-" + std::to_string(stamp) + ".world");
    const auto stored = planet::saveCheckpoint(path, partial, 3, 2, 1);
    checkPublished(failures, *stored, direction, *partialReference, "Rebound inventory");
    const auto restored = planet::loadCheckpoint(path, 1).planet;
    std::filesystem::remove(path);
    world::evictStoredBlocks(*restored.materials->inventory);
    checkPublished(failures, *restored.materials->inventory, direction, *partialReference, "Cold load");

    requireSimulationCondition(failures, filledProfile(*restored.materials->inventory),
                               "Rebuilt 698 retains rock instead of the former gap");
    const auto resumed = planet::advancePlanet(restored, end).value();
    checkPublished(failures, *resumed.materials->inventory, direction, *finalReference, "Cold continuation");
    requireSimulationCondition(failures,
                               world::materialAtPoint(*restored.materials->inventory, point).state ==
                                       world::MaterialState::Empty &&
                                   finalRock.state == world::MaterialState::Single &&
                                   world::materialAtPoint(*resumed.materials->inventory, point) == finalRock,
                               "At -6 m the saved gap fills with the same rock owner as in the direct step");
    return failures;
}

} // namespace derivean::simulation::test
