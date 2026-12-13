#pragma once

#include "PlanetTickTestSteps.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet/fn/PlanetState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <map>

namespace derivean::application::test {

// Only the state at action time can isolate the exact exchange from pressure work and
// fluxes that cross these same root volumes before the first published endpoint.
inline bool verifyExchangeAtOrigin(const world::MaterialInventory& initial,
                                   const simulation::planet::FlowOrigin& origin) {
    if (!origin.inventory || !simulation::time::areSimulationClocksEqual(origin.clock, {})) {
        return false;
    }
    const auto& exchanged = *origin.inventory;
    std::map<std::uint64_t, world::MaterialBalance> expected;
    for (const auto& event : exchanged.history) {
        const auto& donor = world::portionAt(initial, event.route.source);
        if (event.sourceIdentifier != donor.identifier || event.epochSeconds != 0. || event.localSeconds != 0.) {
            return false;
        }
        auto& balance = expected.try_emplace(donor.identifier, donor.balance).first->second;
        balance.mass -= event.amount.mass;
        balance.internalEnergy -= event.amount.internalEnergy;
        for (std::size_t axis = 0; axis < balance.momentum.size(); ++axis) {
            balance.momentum[axis] -= event.amount.momentum[axis];
        }
        if (!expected.emplace(event.recipientIdentifier, event.amount).second) {
            return false;
        }
    }
    for (const auto& event : exchanged.history) {
        for (const auto& address : {event.route.source, event.route.recipient}) {
            const auto& portion = world::portionAt(exchanged, address);
            if (portion.balance != expected.at(portion.identifier)) {
                return false;
            }
        }
    }
    return true;
}

inline bool verifyInterruptedTransfer(bool tilted) {
    using namespace simulation::planet;
    using simulation::time::areSimulationClocksEqual;
    PlanetStepWorker worker;
    PlayerMotionWorker player;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.playerWorker = &player;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.planetState = initializePlanet().value();
    const auto initial = session.planetState.materials;
    const auto nextIdentifier = initial->inventory->nextIdentifier;
    const auto& grid = *session.planetState.grid;
    MaterialTransfer transfer{{2681, 1499.875}, {2681, 1500.125}};
    if (tilted) {
        transfer.first = {2681, 1500., {.yawDegrees = 13., .pitchDegrees = 21., .rollDegrees = 37.}};
        transfer.second.depthMeters = 1500.25;
    }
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
    if (requestPlanetAdvance(session, 1.e-10, transfer)) {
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
    const auto& history = candidate.materials->inventory->history;
    if (history.size() < 2 || (tilted && history.size() <= 2) || !candidate.materials->flowOrigin ||
        !verifyExchangeAtOrigin(*initial->inventory, *candidate.materials->flowOrigin) || changed[0] == control[0] ||
        changed[1] == control[1]) {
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
    return !requestPlanetAdvance(session, 1.e-10, transfer) && drainPlanet(session) &&
           session.snapshotRevision == revision + 1 && session.timeline.completedTicks == 1 &&
           readings(session.planetState) == changed &&
           session.planetState.materials->inventory->history.size() == history.size();
}

} // namespace derivean::application::test
