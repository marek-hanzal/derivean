#pragma once

#include "planet-surface/PlanetTickPacingChecks.hpp"
#include "planet-ticks/PlanetPulseChecks.hpp"
#include "planet-ticks/PlayerTerrainHistoryChecks.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "world-body/fn/Surface.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

inline bool verifyPublishedTerrain(const PlanetSurfaceSessionState& session) {
    const auto& terrain = session.terrain;
    const auto& map = session.surfaceMap;
    if (!matchesPlanetGeometry(session.planetState, map) || map.snapshotRevision != session.snapshotRevision ||
        !terrain || !terrain->planetaryCells || terrain->planetaryCells->grid != map.grid ||
        terrain->planetaryCells->terrain != map.inventory->terrain ||
        terrain->planetaryCells->cellColumns.size() != map.grid->totalCellCount) {
        return false;
    }
    const auto& columns = terrain->planetaryCells->cellColumns;
    for (std::size_t cell = 0; cell < columns.size(); ++cell) {
        const double meters = world::surfaceDisplacementMeters(*map.inventory, cell);
        const double expectedMeters = std::round(meters * 8.) / 8.;
        const double actualMeters = columns[cell].topLayer / 8.;
        if (actualMeters != expectedMeters) {
            std::fprintf(stderr, "[planet-ticks] Cell %zu displacement %.12g m, terrain %.12g m, expected %.12g m\n",
                         cell, meters, actualMeters, expectedMeters);
            return false;
        }
    }
    return true;
}

// Exercise both motion outcomes even when all natural displacements on this
// particular live interval are below the voxel resolution.
inline bool verifyTerrainDuringMotion(const std::shared_ptr<const world::WorldGrid>& grid) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::time;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    session.playerWorker = &playerWorker;
    session.planetState.grid = grid;
    session.hasLanded = true;
    world::MaterialInventory inventory;
    inventory.grid = grid;
    session.terrain = prepareSurfaceRelief(inventory);
    if (!session.terrain) {
        return false;
    }
    const auto boundary = panelSeam(*grid);
    const auto point = [](const world::Vector3Double& direction) {
        return glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    };
    auto& explorer = session.explorer;
    explorer = placeSurfaceExplorer(point(boundary.startDirection) + point(boundary.endDirection));
    explorer.east = glm::normalize(point(grid->cellDirections[boundary.secondCellIndex]) -
                                   point(grid->cellDirections[boundary.firstCellIndex]));
    explorer.south = glm::cross(explorer.east, explorer.up);
    explorer.yawRadians = 0.;
    explorer.chartMeters.x = -1.;
    session.motion.held.lateral = 1.;
    session.playerTargetClock = {0.5};
    advancePlayerClock(session);

    // Keep the result of a half-second walk over the flat seam in flight.
    // The replacement terrain has an 8 km cliff across the same panel seam.
    auto& shifts = inventory.surfaceDisplacementsMeters;
    shifts.resize(grid->totalCellCount);
    shifts[boundary.firstCellIndex] = -4000.;
    shifts[boundary.secondCellIndex] = 4000.;
    session.terrain = prepareSurfaceRelief(inventory, session.terrain);
    if (!session.terrain || !playerWorker.pending() || !collectPlayerStep(session) ||
        !areSimulationClocksEqual(session.motion.confirmed, {}) || explorer.chartMeters.x != -1.) {
        return false;
    }
    advancePlayerClock(session);
    shifts[boundary.firstCellIndex] += 0.01;
    session.terrain = prepareSurfaceRelief(inventory, session.terrain);
    if (!session.terrain || !collectPlayerStep(session) ||
        !areSimulationClocksEqual(session.motion.confirmed, session.playerTargetClock) ||
        readSurfaceExplorerGroundElevationMeters(explorer, grid->planetRadiusMeters, session.terrain.get()) != -4000. ||
        explorer.altitudeMeters != 0. || !(explorer.chartMeters.x < 0. && explorer.chartMeters.x > -1.)) {
        std::fprintf(stderr, "[planet-ticks] Expected a stop before the seam in (-1, 0) m, got %.12g m\n",
                     explorer.chartMeters.x);
        return false;
    }

    // Removing the wall must retire the collision worker's cached tiles as well.
    shifts[boundary.secondCellIndex] = -4000.;
    session.terrain = prepareSurfaceRelief(inventory, session.terrain);
    session.playerTargetClock = {1.};
    return session.terrain && runPlayerStep(session) && explorer.chartMeters.x > 0. && explorer.altitudeMeters == 0.;
}

inline bool verifyPlanetTerrain(const simulation::planet::PlanetState& planet) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::time;
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, planet);
    session.terrain = prepareSurfaceRelief(*session.surfaceMap.inventory);
    if (!verifyPlayerTerrainHistory(planet) || !verifyPlanetPulses(planet) || !verifyTerrainDuringMotion(planet.grid) ||
        !verifyPublishedTerrain(session) || requestPlanetAdvance(session, 1. / 128.)) {
        return false;
    }

    // Even an identical profile in another holder supersedes a pending terrain reservation.
    const auto replacement = std::make_shared<const SurfaceRelief>(*session.terrain);
    session.terrain = replacement;
    if (drainPlanet(session) || !session.failed || session.terrain != replacement || session.snapshotRevision != 1 ||
        session.planetState.materials != planet.materials || !verifyPublishedTerrain(session)) {
        return false;
    }

    constexpr auto period = SDL_NS_PER_SECOND / 128;
    session.hasLanded = false;
    applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Live});
    const auto start = session.liveOriginNanoseconds;
    advanceLivePlanetClock(session, start + 5 * period);
    // Land at another site while the worker is preparing a batch. Only the four
    // pulses after the reserved one belong to the newly placed player.
    constexpr std::size_t site = 2681;
    const auto point = planet.grid->cellDirections.at(site);
    session.explorer = placeSurfaceExplorer({point.coordinateX, point.coordinateY, point.coordinateZ});
    session.hasLanded = true;
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    placePlayerAtCurrentTime(session);
    if (!drainPlanet(session) || session.timeline.completedTicks != 5 || !verifyPublishedTerrain(session) ||
        resolveExplorerCellIndex(session) != site || session.explorer.altitudeMeters != 0. ||
        !areSimulationClocksEqual(session.playerTargetClock, {4. / 128.})) {
        return false;
    }

    // The first reserved pulse preceded landing. Of the four subsequent paid
    // pulses the fourth terrain is current, the preceding three are still owed.
    if (session.terrain->planetaryCells->terrain) {
        const auto& history = session.playerTerrainHistory;
        if (history.size() != 3) {
            std::fprintf(stderr, "[planet-ticks] Retained %zu of three prior live terrains\n", history.size());
            return false;
        }
        for (std::size_t index = 0; index < history.size(); ++index) {
            const auto& earlier = history[index].terrain;
            const auto& later = index + 1 == history.size() ? session.terrain : history[index + 1].terrain;
            if (!earlier->planetaryCells->terrain ||
                earlier->planetaryCells->terrain == later->planetaryCells->terrain ||
                later->revision != earlier->revision + 1 ||
                !areSimulationClocksEqual(history[index].end, {static_cast<double>(index + 1) / 128.})) {
                return false;
            }
        }
    }
    const auto previous = session.terrain;
    const auto granted = session.playerTargetClock;
    advancePlayerClock(session);
    advanceLivePlanetClock(session, start + 6 * period);
    if (!playerWorker.pending() || !drainPlanet(session) || session.timeline.completedTicks != 6 ||
        !verifyPublishedTerrain(session) || !collectPlayerStep(session)) {
        return false;
    }
    // A committed successor does not retire the earlier grant. A new detailed
    // terrain may change even if all coarse voxel tops remain the same.
    const bool unchanged =
        previous->planetaryCells->terrain == session.terrain->planetaryCells->terrain &&
        std::ranges::equal(previous->planetaryCells->cellColumns, session.terrain->planetaryCells->cellColumns, {},
                           &SurfaceVoxelColumn::topLayer, &SurfaceVoxelColumn::topLayer);
    if (unchanged != (previous == session.terrain) || !session.playerTerrainHistory.empty() ||
        !areSimulationClocksEqual(session.motion.confirmed, granted)) {
        return false;
    }
    return runPlayerStep(session) && areSimulationClocksEqual(session.motion.confirmed, {5. / 128.}) &&
           glm::length(session.explorer.chartMeters) > 0. && session.explorer.altitudeMeters == 0.;
}

} // namespace derivean::application::test
