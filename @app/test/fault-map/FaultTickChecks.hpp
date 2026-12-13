#pragma once

#include "planet-surface/PlanetTickTestSteps.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetState.hpp"

namespace derivean::application::test {

inline bool verifyFaultTicks() {
    using namespace simulation::planet;
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    PlanetStepWorker worker;
    PlanetSurfaceSessionState session;
    session.navigation.opened = true;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.planetWorker = &worker;
    session.planetState = initializePlanet().value();
    auto& planet = session.planetState;
    const bool hasSource = planet.materials->faultSurvey != nullptr;
    if (!hasSource) {
        auto materials = std::make_shared<PlanetMaterials>(*planet.materials);
        auto intact = std::make_shared<FaultSurvey>();
        intact->tracesByCell.resize(planet.grid->totalCellCount);
        materials->faultSurvey = std::move(intact);
        planet.materials = std::move(materials);
    }
    prepareTickMap(session);
    auto& map = session.surfaceMap;
    if (requestPlanetAdvance(session, 0.25)) {
        return false;
    }
    setPlanetLayer(session, Mode::Faults);
    if (session.navigation.mapMode != Mode::Faults ||
        !moveVolumeSlice(session, ui::PlanetGridControlAction::Depth::Inward)) {
        return false;
    }
    const auto selectedDepth = map.volumeDepthMeters;
    if (!drainPlanet(session) || map.volumeDepthMeters != selectedDepth ||
        map.faultSurvey != planet.materials->faultSurvey || (hasSource && !map.faultSurvey) ||
        session.navigation.mapMode != (map.faultSurvey ? Mode::Faults : Mode::NaturalSurface)) {
        return false;
    }
    // A foreign survey for the same grid must not pass the atomic publication check.
    const auto revision = session.snapshotRevision;
    if (requestPlanetAdvance(session, 0.25)) {
        return false;
    }
    auto foreign = std::make_shared<FaultSurvey>();
    foreign->tracesByCell.resize(planet.grid->totalCellCount);
    map.faultSurvey = std::move(foreign);
    const bool rejected = !drainPlanet(session) && session.failed && session.snapshotRevision == revision;
    std::printf("[fault-tick] layer and depth during step, published survey %d, foreign survey rejected %d\n",
                planet.materials->faultSurvey != nullptr, rejected);
    return rejected;
}

} // namespace derivean::application::test
