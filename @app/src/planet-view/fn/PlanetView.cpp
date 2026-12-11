#include "planet-view/fn/PlanetView.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "planet/constant/PlanetConstants.hpp"

namespace derivean::application {

PlanetView readPlanetView(const PlanetSurfaceSessionState& session) {
    const auto& navigation = session.navigation;
    const auto page = session.launchMode == PlanetLaunchMode::GenerationInspector
                          ? session.inspector->planetInspectorPage()
                          : std::nullopt;
    return {navigation.opened,
            navigation.camera.orbitalFlatMapEnabled,
            navigation.mapMode,
            navigation.showRegionGrid,
            session.inspector->visible(),
            page};
}

void setPlanetLayer(PlanetSurfaceSessionState& session, engine::camera::OrbitalDiagnosticOverlayMode mode) {
    if (mode != session.navigation.mapMode) {
        session.navigation.mapMode = mode;
        session.surfaceMap.visualRevision = session.nextSurfaceMapRevision++;
    }
}

const char* applyPlanetView(PlanetSurfaceSessionState& session, const PlanetView& view) {
    auto& navigation = session.navigation;
    if (view.hudVisible && !session.window) {
        return "The headless renderer has no HUD resources.";
    }
    const auto stage = resolveCurrentPlanetSessionStage(session);
    if (!view.mapOpen && isGlobeExitLocked(stage)) {
        return "Finish generation and choose a landing site before entering the surface.";
    }
    constexpr double radiusMeters = simulation::planet::planetReferenceRadiusMeters;
    if (navigation.opened != view.mapOpen) {
        const auto aspectRatio =
            input::computeDrawableAspectRatio(session.viewport.pixelWidth, session.viewport.pixelHeight);
        setSurfaceNavigationOpen(view.mapOpen, session.window, navigation, session.controls, session.explorer,
                                 radiusMeters, aspectRatio);
        session.teleport->cancel();
        queuePlanetSurfaceMotion(session, SDL_GetTicksNS(), requestedSurfacePose(session));
    }
    navigation.camera.orbitalFlatMapEnabled = view.flat;
    navigation.showRegionGrid = view.voronoi;
    setPlanetLayer(session, view.layer);
    if (view.mapOpen) {
        keepGlobeCameraOutsideMoon(navigation.camera, session.planetState.astronomy.moon, radiusMeters);
    }
    if (view.inspectorPage) {
        session.inspector->selectPlanetInspectorPage(*view.inspectorPage);
    }
    session.inspector->setVisible(view.hudVisible);
    return nullptr;
}

} // namespace derivean::application
