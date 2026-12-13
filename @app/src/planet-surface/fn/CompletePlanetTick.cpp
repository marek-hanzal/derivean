#include "planet-surface/fn/CompletePlanetTick.hpp"

#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface/fn/PlanetPacing.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdio>
#include <exception>
#include <numbers>
#include <utility>

namespace derivean::application {

namespace {
using namespace simulation::time;
using namespace simulation::chronology;

void finishRequest(PlanetSurfaceSessionState& session) {
    session.activeGenerationStepStart.reset();
    session.playerTickPending = false;
    session.computing = session.advancing = false;
}

bool matchesSolarEnergy(const simulation::planet::PlanetState& planet,
                        const render::world::PlanetSurfaceMapLayer& layer, const SimulationClock& start) {
    if (!planet.incidentSolarEnergy) {
        return render::world::isEmptyPlanetSurfaceMapLayer(layer);
    }
    const auto duration = readSolarEnergyIntervalSeconds(planet);
    return duration && *duration == layer.durationSeconds &&
           *duration == computeSimulationClockDifferenceSeconds(planet.clock, start) &&
           render::world::coversPlanetGrid(layer, *planet.grid);
}

bool publishPlanetTick(PlanetSurfaceSessionState& session, PlanetStepResult& result) {
    const auto& timeline = session.timeline;
    const auto target = timeline.targetClock;
    if (!result.candidate || !areSimulationClocksEqual(session.planetState.clock, timeline.confirmedClock)) {
        return false;
    }
    auto& next = *result.candidate;
    const bool materialsChanged = next.materials != result.inputMaterials;
    if (!areSimulationClocksEqual(next.clock, target) || !next.grid || next.grid != session.planetState.grid ||
        next.configuration.seed != session.planetState.configuration.seed || !next.materials ||
        result.inputMaterials != session.planetState.materials ||
        (materialsChanged &&
         (result.map.grid != next.grid || !render::world::coversPlanetGrid(result.map.magmaTemperature, *next.grid) ||
          !render::world::coversPlanetGrid(result.map.freeSurface, *next.grid) ||
          !render::world::coversPlanetGrid(result.map.magmaBuoyancy, *next.grid) ||
          !render::world::coversPlanetGrid(result.map.surfaceContactTemperature, *next.grid) ||
          !render::world::coversPlanetGrid(result.map.silicateVapor, *next.grid) ||
          !render::world::coversPlanetGrid(result.map.meltFraction, *next.grid))) ||
        !render::world::coversPlanetGrid(result.map.solarIrradiance, *next.grid) ||
        !matchesSolarEnergy(next, result.map.solarEnergy, timeline.confirmedClock)) {
        return false;
    }

    if (materialsChanged &&
        (result.map.materials != next.materials || result.map.inventory != next.materials->inventory ||
         !render::world::setVolumeDepth(result.map, session.surfaceMap.volumeDepthMeters))) {
        return false;
    }

    // Use the camera as it is now, including input received during the computation.
    auto navigation = session.navigation;
    if (navigation.opened) {
        if (!navigation.camera.orbitalFlatMapEnabled) {
            navigation.camera.orbitalAzimuthRadians =
                std::remainder(navigation.camera.orbitalAzimuthRadians + next.astronomy.planet.wrappedSpinPhaseRadians -
                                   session.planetState.astronomy.planet.wrappedSpinPhaseRadians,
                               2.0 * std::numbers::pi);
        }
        keepGlobeCameraOutsideMoon(navigation.camera, next.astronomy.moon, next.grid->planetRadiusMeters);
    }
    const bool generating = !isPlanetGenerationComplete(timeline.confirmedClock);
    const bool enteringLivePlay = generating && isPlanetGenerationComplete(target);
    const bool committed = engine::commitSimulationTick(session.timeline, target, [&]() noexcept {
        session.playerTargetClock = reservedPlayerClock(session);
        session.navigation = navigation;
        session.planetState = std::move(next);
        if (materialsChanged) {
            // The grid is unchanged. Keep the volume slice selected while the worker was running.
            session.surfaceMap.inventory = std::move(result.map.inventory);
            session.surfaceMap.materials = std::move(result.map.materials);
            session.surfaceMap.cellVolume = std::move(result.map.cellVolume);
            session.surfaceMap.materialSlice = std::move(result.map.materialSlice);
            session.surfaceMap.surfaceContactTemperature = std::move(result.map.surfaceContactTemperature);
            session.surfaceMap.silicateVapor = std::move(result.map.silicateVapor);
            session.surfaceMap.magmaTemperature = std::move(result.map.magmaTemperature);
            session.surfaceMap.freeSurface = std::move(result.map.freeSurface);
            session.surfaceMap.magmaBuoyancy = std::move(result.map.magmaBuoyancy);
            session.surfaceMap.meltFraction = std::move(result.map.meltFraction);
            session.surfaceMap.upperLayerDepthMeters = result.map.upperLayerDepthMeters;
        }
        session.surfaceMap.solarIrradiance = std::move(result.map.solarIrradiance);
        session.surfaceMap.solarEnergy = std::move(result.map.solarEnergy);
        using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
        if (navigation.mapMode == Mode::SolarIrradiance || navigation.mapMode == Mode::SolarEnergy ||
            (materialsChanged && navigation.mapMode != Mode::CellArea && navigation.mapMode != Mode::NaturalSurface)) {
            session.surfaceMap.visualRevision = session.nextSurfaceMapRevision++;
        }
        session.surfaceMap.snapshotRevision = ++session.snapshotRevision;
        session.benchmark.lastStepWallMilliseconds = result.computeWallMilliseconds;
        if (generating) {
            session.benchmark.cumulativeGenerationWallMilliseconds += result.computeWallMilliseconds;
        }
        ++session.benchmark.completedStepCount;
    });
    if (committed && enteringLivePlay) {
        session.runningClock = false;
        pausePlayerClock(session);
    }
    return committed;
}

} // namespace

void rejectPlanetTick(PlanetSurfaceSessionState& session) {
    std::fprintf(stderr, "[surface] Rejected tick at %.17g + %.17g s.\n", session.timeline.targetClock.epochSeconds,
                 session.timeline.targetClock.localSeconds);
    engine::rejectSimulationTick(session.timeline);
    session.planetWorker->discardPending();
    finishRequest(session);
    session.failed = true;
    session.runningClock = false;
    pausePlayerClock(session);
}

void completePlanetTick(PlanetSurfaceSessionState& session) try {
    auto results = session.planetWorker->takeReady();
    if (!results) {
        return;
    }
    if (results->empty() || !engine::hasUnfinishedTick(session.timeline) ||
        !publishPlanetTick(session, results->front())) {
        rejectPlanetTick(session);
        return;
    }
    // Each additional candidate consumed the immediately preceding candidate.
    // Admit it only after that predecessor has actually committed.
    for (std::size_t index = 1; index < results->size() && session.runningClock; ++index) {
        auto& step = (*results)[index];
        const auto period = planetTickPeriodNanoseconds(session.timeline.confirmedClock);
        // Landing may have happened since the first reservation.
        session.playerTickPending = session.hasLanded;
        if (!engine::acceptSimulationTick(session.timeline, step.target) || !publishPlanetTick(session, step)) {
            rejectPlanetTick(session);
            return;
        }
        session.liveOriginNanoseconds += period;
    }
    finishRequest(session);
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[surface] Tick preparation failed: %s\n", failure.what());
    rejectPlanetTick(session);
}

} // namespace derivean::application
