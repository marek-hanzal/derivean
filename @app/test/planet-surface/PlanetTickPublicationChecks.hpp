#pragma once

#include "PlanetTickTestSteps.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetState.hpp"

#include <utility>

namespace derivean::application::test {

inline bool verifyPlanetPublication() {
    using namespace simulation::planet;
    using namespace simulation::time;
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    PlanetStepWorker worker;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.planetState = initializePlanet().value();
    prepareTickMap(session);
    setPlanetLayer(session, Mode::SolarEnergy);
    const auto& map = session.surfaceMap;
    const auto initialRevision = map.visualRevision;
    const auto initialPlanet = session.planetState;
    const auto initialVolumes = map.cellVolume.values;
    const auto rolledBack = [&] {
        return !session.computing && !session.advancing && session.failed && !worker.pendingStepProgressFraction() &&
               session.snapshotRevision == 1 && map.snapshotRevision == 1 && map.visualRevision == initialRevision &&
               session.timeline.acceptedTicks == 0 && session.timeline.completedTicks == 0 &&
               areSimulationClocksEqual(session.planetState.clock, {}) &&
               areSimulationClocksEqual(session.timeline.confirmedClock, {}) &&
               areSimulationClocksEqual(session.timeline.targetClock, {}) &&
               session.planetState.grid == initialPlanet.grid && map.inventory == initialPlanet.materials->inventory &&
               map.cellVolume.values == initialVolumes &&
               render::world::isEmptyPlanetSurfaceMapLayer(map.solarEnergy) &&
               map.solarIrradiance.values == initialPlanet.incidentSolarIrradianceWattsPerSquareMeter;
    };

    constexpr double intervalSeconds = 0.25;
    if (requestPlanetAdvance(session, intervalSeconds)) {
        return false;
    }
    rejectPlanetTick(session);
    if (!rolledBack() || requestPlanetAdvance(session, intervalSeconds)) {
        return false;
    }
    // A job must identify its own run even if a different session shares the same immutable input.
    ++session.worldRunIdentifier;
    ++session.surfaceMap.worldRunIdentifier;
    if (drainPlanet(session) || !rolledBack()) {
        std::fprintf(stderr, "[planet-ticks] Foreign run committed %llu ticks, expected zero\n",
                     static_cast<unsigned long long>(session.timeline.completedTicks));
        return false;
    }
    if (requestPlanetAdvance(session, intervalSeconds)) {
        return false;
    }
    // A stale result cannot advance another revision of the same run.
    ++session.snapshotRevision;
    ++session.surfaceMap.snapshotRevision;
    if (drainPlanet(session) || session.snapshotRevision != 2 || map.snapshotRevision != 2) {
        return false;
    }
    --session.snapshotRevision;
    --session.surfaceMap.snapshotRevision;
    if (!rolledBack() || requestPlanetAdvance(session, intervalSeconds)) {
        return false;
    }
    // A replacement holder can reference the same immutable inventory. The worker must still
    // have consumed exactly the version being advanced at publication.
    const auto replacement = std::make_shared<const PlanetMaterials>(*initialPlanet.materials);
    session.planetState.materials = replacement;
    if (drainPlanet(session) || !rolledBack() || session.planetState.materials != replacement ||
        requestPlanetAdvance(session, intervalSeconds)) {
        return false;
    }
    auto& colors = session.surfaceMap.cellArea.colors;
    const auto lastColor = colors.back();
    colors.pop_back();
    if (drainPlanet(session) || !rolledBack()) {
        return false;
    }
    colors.push_back(lastColor);
    if (!map.hydrostatics || !map.hydrostaticProfile || requestPlanetAdvance(session, intervalSeconds)) {
        return false;
    }
    const auto profile = std::exchange(session.surfaceMap.hydrostaticProfile, {});
    if (drainPlanet(session) || !rolledBack()) {
        return false;
    }
    session.surfaceMap.hydrostaticProfile = profile;
    if (requestPlanetAdvance(session, intervalSeconds) || !drainPlanet(session) ||
        map.visualRevision <= initialRevision || map.solarEnergy.durationSeconds != intervalSeconds ||
        !matchesPlanetSunlight(session.planetState, map.solarIrradiance, map.solarEnergy)) {
        return false;
    }

    // A jump beyond one solar day must retire the previous energy interval.
    const auto previousRevision = map.visualRevision;
    const auto jumpSeconds = session.planetState.astronomy.planet.solarDaySeconds + 1.;
    const auto target = advanceSimulationClock(session.planetState.clock, jumpSeconds);
    return !requestPlanetAdvance(session, jumpSeconds) && drainPlanet(session) &&
           areSimulationClocksEqual(session.timeline.confirmedClock, target) &&
           matchesPlanetGeometry(session.planetState, map) && session.planetState.grid == initialPlanet.grid &&
           map.hydrostaticProfile == initialPlanet.materials->hydrostaticProfile &&
           map.cellVolume.values == initialVolumes && map.visualRevision > previousRevision &&
           map.snapshotRevision == 3 && session.snapshotRevision == 3 && !session.planetState.incidentSolarEnergy &&
           render::world::isEmptyPlanetSurfaceMapLayer(map.solarEnergy) &&
           map.solarIrradiance.values != initialPlanet.incidentSolarIrradianceWattsPerSquareMeter;
}

} // namespace derivean::application::test
