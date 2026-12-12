#include "planet-view/fn/PlanetView.hpp"
#include "world-archive/schema/BlockReadError.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-probe/fn/TransferHistory.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include <numeric>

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
            session.surfaceMap.volumeDepthMeters,
            session.inspector->visible(),
            page};
}

namespace {
bool setDepth(PlanetSurfaceSessionState& session, double depthMeters) {
    auto& map = session.surfaceMap;
    if (depthMeters == map.volumeDepthMeters) {
        return true;
    }
    if (!render::world::setVolumeDepth(map, depthMeters)) {
        return false;
    }
    map.visualRevision = session.nextSurfaceMapRevision++;
    return true;
}
} // namespace

bool moveVolumeSlice(PlanetSurfaceSessionState& session, ui::PlanetGridControlAction::Depth action) try {
    using Depth = ui::PlanetGridControlAction::Depth;
    const auto& grid = *session.planetState.grid;
    if (action == Depth::Top) {
        return setDepth(session, grid.planetRadiusMeters - grid.outerRadiusMeters);
    }
    if (action == Depth::Surface || action == Depth::Center) {
        return setDepth(session, action == Depth::Surface ? 0.0 : grid.planetRadiusMeters);
    }

    const bool inward = action == Depth::Inward || action == Depth::InnerBoundary;
    const double current = session.surfaceMap.volumeDepthMeters;
    double next = inward ? grid.planetRadiusMeters : grid.planetRadiusMeters - grid.outerRadiusMeters;
    const auto consider = [&](double depth) {
        if (inward ? (current < depth && depth < next) : (next < depth && depth < current)) {
            next = depth;
        }
    };
    consider(0.0);
    const auto& radii = grid.sphericalRadiiMeters;
    if (action == Depth::InnerBoundary || action == Depth::OuterBoundary) {
        // Only spherical faces have one depth across every ray on this map.
        if (inward && current >= grid.planetRadiusMeters - radii.front()) {
            return true;
        }
        for (double radius : radii) {
            consider(grid.planetRadiusMeters - radius);
        }
        return setDepth(session, next);
    }
    // Ordinary layer midpoints skip a voxel-sized edit. Let Inward and
    // Outward stop at both endpoints of the latest exchange.
    for (const auto& event : simulation::planet::latestMaterialTransfers(*session.planetState.materials->inventory)) {
        if (event.source.edgeMeters > 0.) {
            consider(grid.planetRadiusMeters - world::computeVectorLength(event.source.centerMeters));
            consider(grid.planetRadiusMeters - world::computeVectorLength(event.recipient.centerMeters));
        }
    }
    for (std::size_t index = 1; index < radii.size(); ++index) {
        consider(grid.planetRadiusMeters - std::midpoint(radii[index - 1], radii[index]));
    }
    // Below the spherical shells the same depth crosses different cells along each ray.
    for (std::uint32_t index = 1; index < grid.panelWidth; ++index) {
        consider(grid.planetRadiusMeters - radii.front() * index / grid.panelWidth);
    }
    return setDepth(session, next);
} catch (const world::BlockReadError& failure) {
    SDL_LogError(SDL_LOG_CATEGORY_APPLICATION, "%s", failure.what());
    return false;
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
    if (!setDepth(session, view.depthMeters)) {
        return "depthMeters lies outside the world grid.";
    }
    const double radiusMeters = session.planetState.grid->planetRadiusMeters;
    if (navigation.opened != view.mapOpen) {
        const auto aspectRatio =
            input::computeDrawableAspectRatio(session.viewport.pixelWidth, session.viewport.pixelHeight);
        setSurfaceNavigationOpen(view.mapOpen, session.window, navigation, session.controls, session.explorer,
                                 radiusMeters, aspectRatio);
        session.teleport->cancel();
        queuePlanetSurfaceMotion(session, SDL_GetTicksNS(), requestedSurfacePose(session));
    }
    navigation.camera.orbitalFlatMapEnabled = view.flat;
    navigation.showRegionGrid = view.grid;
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
