#include "planet-view/fn/PlanetView.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"

namespace derivean::application {

void setPlanetLayer(PlanetSurfaceSessionState& session, engine::camera::OrbitalDiagnosticOverlayMode mode) {
    if (mode != session.navigation.mapMode) {
        render::world::refreshPlanetSurfaceMapGradientOverlays(mode, session.surfaceMap);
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
    constexpr double radiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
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
    navigation.showVectorOverlay = view.vectors;
    navigation.showEdgeOverlay = view.edges;
    setPlanetLayer(session, view.layer);
    if (view.mapOpen) {
        keepGlobeCameraOutsideMoon(navigation.camera, session.astronomy.moon, radiusMeters);
    }
    session.inspector->setVisible(view.hudVisible);
    return nullptr;
}

} // namespace derivean::application
