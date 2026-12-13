#include "planet-view/fn/PlanetView.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-support-map/fn/PrepareSupportLayer.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "world-archive/schema/BlockReadError.hpp"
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
using Mode = engine::camera::OrbitalDiagnosticOverlayMode;

bool prepareLayer(render::world::PlanetSurfaceMap& map, Mode mode) try {
    map.supportReadFailed = !render::world::prepareSupportLayer(map, mode);
    return !map.supportReadFailed;
} catch (const world::BlockReadError& failure) {
    SDL_LogError(SDL_LOG_CATEGORY_APPLICATION, "Checkpoint read failed for the support layer: %s", failure.what());
    map.supportReadFailed = true;
    return false;
}

bool setDepth(PlanetSurfaceSessionState& session, double depthMeters) try {
    auto& map = session.surfaceMap;
    map.depthReadFailed = false;
    if (depthMeters == map.volumeDepthMeters) {
        return true;
    }
    if (!render::world::setVolumeDepth(map, depthMeters)) {
        return false;
    }
    session.navigation.mapMode = render::world::availableDepthLayer(map, session.navigation.mapMode);
    if (session.navigation.mapMode == Mode::ShearStrength && !prepareLayer(map, Mode::ShearStrength)) {
        return false;
    }
    map.visualRevision = session.nextSurfaceMapRevision++;
    return true;
} catch (const world::BlockReadError& failure) {
    SDL_LogError(SDL_LOG_CATEGORY_APPLICATION, "Checkpoint read failed at depth %.17g m: %s", depthMeters,
                 failure.what());
    session.surfaceMap.depthReadFailed = true;
    return false;
}
} // namespace

bool moveVolumeSlice(PlanetSurfaceSessionState& session, ui::PlanetGridControlAction::Depth action) {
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
    // A shallow fracture can end well above the first shell midpoint. Include
    // the local surface, each section midpoint and its base in the depth walk.
    const auto& survey = session.surfaceMap.faultSurvey;
    if (session.navigation.mapMode == Mode::Faults && survey) {
        const auto probe = resolveCurrentProbedPlanetCell(session, resolveCurrentPlanetSessionStage(session));
        if (probe && probe->gridCellIndex < survey->tracesByCell.size()) {
            const double top = -probe->surfaceHeightMeters;
            for (const auto index : survey->tracesByCell[probe->gridCellIndex]) {
                if (index >= survey->traces.size()) {
                    return false;
                }
                consider(top);
                const auto depth = survey->traces[index].depthMeters;
                if (action == Depth::Inward || action == Depth::Outward) {
                    consider(top + 0.5 * depth);
                }
                consider(top + depth);
            }
        }
    }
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
    for (std::size_t index = 1; index < radii.size(); ++index) {
        consider(grid.planetRadiusMeters - std::midpoint(radii[index - 1], radii[index]));
    }
    // Below the spherical shells the same depth crosses different cells along each ray.
    for (std::uint32_t index = 1; index < grid.panelWidth; ++index) {
        consider(grid.planetRadiusMeters - radii.front() * index / grid.panelWidth);
    }
    return setDepth(session, next);
}

void setPlanetLayer(PlanetSurfaceSessionState& session, engine::camera::OrbitalDiagnosticOverlayMode mode) {
    mode = render::world::availableDepthLayer(session.surfaceMap, mode);
    if (!prepareLayer(session.surfaceMap, mode)) {
        // Reopening the map can reveal a remembered layer with no data in this new snapshot.
        if (session.navigation.mapMode != mode) {
            return;
        }
        mode = Mode::NaturalSurface;
    }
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
    if (render::world::requiresHydrostaticProfile(view.layer) &&
        !render::world::hasHydrostaticLayers(session.surfaceMap)) {
        return "Hydrostatic profile unavailable.";
    }
    if (view.layer == Mode::Relief && !render::world::hasRelief(session.surfaceMap)) {
        return "Surface or basal relief unavailable.";
    }
    if (view.layer == Mode::Lava && !render::world::hasLavaSurvey(session.surfaceMap)) {
        return "Lava deposits require a thermal interval with marker positions. Advance the planet first.";
    }
    if (view.layer == Mode::Magma && !render::world::hasMagmaPaths(session.surfaceMap)) {
        return "Magma transport requires a thermal interval. Advance the planet first.";
    }
    if (view.layer == Mode::Plates && !render::world::hasPlateSurvey(session.surfaceMap)) {
        return "Plates require a surveyed thermal interval. Advance the planet first.";
    }
    if (view.layer == Mode::Faults && !render::world::hasFaultSurvey(session.surfaceMap)) {
        return "Fault survey unavailable.";
    }
    if (view.layer == engine::camera::OrbitalDiagnosticOverlayMode::SurfaceHeight &&
        !render::world::selectPlanetSurfaceMapLayer(session.surfaceMap, view.layer)) {
        return "Surface height unavailable.";
    }
    if (render::world::isMantleLayer(view.layer)) {
        const auto& map = session.surfaceMap;
        if (!map.mantleFlow || !engine::coversMantleGrid(*map.mantleFlow, *map.grid)) {
            return "Mantle layers require a thermal interval. Advance the planet first.";
        }
        if (!render::world::intersectsMantle(map, view.depthMeters) ||
            (view.depthMeters == map.volumeDepthMeters && !render::world::hasMantleLayers(map))) {
            return "Mantle layers require a silicate depth. Try depthMeters 750.";
        }
    }
    // Read the depth-independent column before publishing any change to the requested view.
    if (view.layer == Mode::ShellThickness && !prepareLayer(session.surfaceMap, view.layer)) {
        return "Supporting shell thickness unavailable. Previous view retained.";
    }
    if (!setDepth(session, view.depthMeters)) {
        return session.surfaceMap.depthReadFailed ? "Checkpoint read failed. Previous depth retained."
                                                  : "depthMeters lies outside the world grid.";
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
