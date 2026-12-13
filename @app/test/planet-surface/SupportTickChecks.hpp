#pragma once

#include "PlanetTickTestSteps.hpp"
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetState.hpp"
#include "shell-support/fn/ShellThickness.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"

namespace derivean::application::test {

inline bool verifySupportTicks() {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    using namespace simulation::planet;
    using namespace render::world;
    PlanetStepWorker worker;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.navigation.opened = true;
    session.planetState = initializePlanet().value();
    prepareTickMap(session);
    const auto& map = session.surfaceMap;
    if (requestPlanetAdvance(session, .25)) {
        return false;
    }
    // The first step started before the selection, the second includes the column projection on its worker.
    setPlanetLayer(session, Mode::ShellThickness);
    const auto updatedColumn = [&] {
        return drainPlanet(session) && map.inventory == session.planetState.materials->inventory &&
               selectPlanetSurfaceMapLayer(map, Mode::ShellThickness) &&
               isEmptyPlanetSurfaceMapLayer(map.shearStrength) &&
               map.shellThickness.values.at(0) == shellThicknessMeters(*map.inventory, *map.hydrostaticProfile, 0);
    };
    if (!updatedColumn() || requestPlanetAdvance(session, .25) || !updatedColumn() ||
        requestPlanetAdvance(session, .25)) {
        return false;
    }
    setPlanetLayer(session, Mode::ShearStrength);
    if (!moveVolumeSlice(session, ui::PlanetGridControlAction::Depth::Inward) || !drainPlanet(session) ||
        requestPlanetAdvance(session, .25) || !drainPlanet(session) ||
        !isEmptyPlanetSurfaceMapLayer(map.shellThickness) || !selectPlanetSurfaceMapLayer(map, Mode::ShearStrength)) {
        return false;
    }
    const auto thermal = readMapSilicate(map, 0);
    if (!thermal ||
        silicateStrength(*thermal, map.hydrostatics->selected.pressurePascals).value().retainedShearStrengthPascals !=
            map.shearStrength.values.at(0)) {
        return false;
    }
    session.navigation.opened = false;
    if (requestPlanetAdvance(session, .25) || !drainPlanet(session) ||
        !isEmptyPlanetSurfaceMapLayer(map.shearStrength)) {
        return false;
    }
    session.navigation.opened = true;
    setPlanetLayer(session, session.navigation.mapMode);
    return session.navigation.mapMode == Mode::ShearStrength && selectPlanetSurfaceMapLayer(map, Mode::ShearStrength);
}

} // namespace derivean::application::test
