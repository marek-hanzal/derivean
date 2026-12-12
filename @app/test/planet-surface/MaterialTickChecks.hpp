#pragma once

#include "PlanetTickTestSteps.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet/fn/PlanetState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

namespace derivean::application::test {

inline bool verifyInterruptedTransfer() {
    using namespace simulation::planet;
    using simulation::time::areSimulationClocksEqual;
    PlanetStepWorker worker;
    PlayerMotionWorker player;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.playerWorker = &player;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.planetState = initializePlanet({42, world::standardPanelWidth}).value();
    const auto initial = session.planetState.materials;
    const auto nextIdentifier = initial->inventory->nextIdentifier;
    const auto& grid = *session.planetState.grid;
    const MaterialTransfer transfer{{668, 1499.875}, {668, 1500.125}};
    const auto readings = [&](const PlanetState& state) {
        const auto& stock = *state.materials->inventory;
        const auto read = [&](const TransferSite& site) {
            const auto cube =
                world::probeCube(grid, grid.cellDirections.at(site.cellIndex), site.depthMeters, site.voxel);
            const auto region = world::materialAtPoint(stock, cube.centerMeters);
            const auto portion = world::portionAt(stock, region.owners.at(0));
            return std::pair{portion.identifier, portion.balance};
        };
        return std::array{read(transfer.first), read(transfer.second)};
    };
    const auto control = readings(session.planetState);
    const auto revision = session.snapshotRevision;
    const auto run = session.worldRunIdentifier;
    if (requestPlanetAdvance(session, 1., transfer)) {
        return false;
    }
    // Hold the real worker result at the publication boundary, independent of scheduler speed.
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
    auto ready = worker.takeReady();
    while (!ready && std::chrono::steady_clock::now() < deadline) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
        ready = worker.takeReady();
    }
    if (!ready || ready->size() != 1 || !ready->front().candidate) {
        return false;
    }
    const auto& candidate = *ready->front().candidate;
    const auto changed = readings(candidate);
    if (candidate.materials->inventory->history.size() != 2 || changed[0] == control[0] || changed[1] == control[1]) {
        return false;
    }
    rejectPlanetTick(session);
    if (session.computing || session.advancing || !session.failed || session.planetState.materials != initial ||
        session.snapshotRevision != revision || session.worldRunIdentifier != run || session.timeline.acceptedTicks ||
        session.timeline.completedTicks || !areSimulationClocksEqual(session.planetState.clock, {}) ||
        !areSimulationClocksEqual(session.timeline.confirmedClock, {}) ||
        !areSimulationClocksEqual(session.timeline.targetClock, {}) ||
        initial->inventory->nextIdentifier != nextIdentifier || !initial->inventory->history.empty() ||
        !initial->inventory->partition.empty() || readings(session.planetState) != control) {
        return false;
    }
    return !requestPlanetAdvance(session, 1., transfer) && drainPlanet(session) &&
           session.snapshotRevision == revision + 1 && session.timeline.completedTicks == 1 &&
           readings(session.planetState) == changed && session.planetState.materials->inventory->history.size() == 2;
}

} // namespace derivean::application::test
