#include "planet-surface/fn/ProcessPlanetSurfaceEvents.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-event-navigation/fn/ApplyPlanetEventMapAction.hpp"
#include "planet-session/fn/PlanetSessionInputGuard.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "surface-eclipse-look/fn/LookTowardEclipse.hpp"

#include <utility>

namespace derivean::application {

namespace {

using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double planetSurfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;

} // namespace

void processPlanetSurfaceEvents(PlanetSurfaceSessionState& session, input::DesktopEventQueue& events) {
    session.navigation.sessionStage = resolveCurrentPlanetSessionStage(session);
    SDL_Event event{};
    while (events.poll(event)) {
        session.navigation.sessionStage = resolveCurrentPlanetSessionStage(session);
        if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED || event.type == SDL_EVENT_WINDOW_RESIZED ||
            event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED) {
            session.teleport->cancel();
            if (const auto resized = input::readDesktopViewport(session.window)) {
                session.viewport = *resized;
                session.inspector->resizeViewport(resized->pixelWidth, resized->pixelHeight,
                                                  input::computeWindowPixelDensity(*resized));
            }
        }
        if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_F1) {
            if (!event.key.repeat) {
                session.inspector->setVisible(!session.inspector->visible());
            }
            continue;
        }
        const bool wasLanded = session.hasLanded;
        auto requestedPose = requestedSurfacePose(session);
        if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_E && !event.key.repeat &&
            !session.navigation.opened) {
            if (lookTowardEclipse(requestedPose, readPlanetSurfaceSky(session), planetSurfaceRadiusMeters)) {
                queuePlanetSurfaceMotion(session, event, requestedPose);
                session.teleport->cancel();
            }
            continue;
        }
        if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_0 && !event.key.repeat &&
            session.navigation.sessionStage != PlanetSessionStage::Generating &&
            session.navigation.sessionStage != PlanetSessionStage::ChooseLanding) {
            applyPlanetTimeControl(session,
                                   {session.runningClock || session.advancing ? TimeAction::Pause : TimeAction::Live});
            continue;
        }
        if (handleSurfaceNavigation(event, session.window, session.viewport, *session.inspector, session.navigation,
                                    session.controls, session.explorer, planetSurfaceRadiusMeters,
                                    !session.computing)) {
            if (session.navigation.opened) {
                keepGlobeCameraOutsideMoon(session.navigation.camera, session.astronomy.moon,
                                           planetSurfaceRadiusMeters);
            }
            if (session.navigation.opened || !session.controls.lookCaptured) {
                session.teleport->cancel();
            }
            if (std::exchange(session.navigation.landingConfirmedByAction, false) &&
                (session.navigation.sessionStage == PlanetSessionStage::ChooseLanding ||
                 session.navigation.sessionStage == PlanetSessionStage::GenerationInspector)) {
                confirmPlanetLandingAtSite(session.window, *session.inspector, session.navigation, session.controls,
                                           *session.teleport, session.explorer, planetSurfaceRadiusMeters,
                                           session.hasLanded);
            }
            if (!wasLanded && session.hasLanded) {
                applyPlanetTimeControl(session, {TimeAction::Live});
            }
            queuePlanetSurfaceMotion(session, event, requestedPose);
            continue;
        }
        if (isKeyBlockedByGlobeLock(event, session.navigation.sessionStage, session.navigation.opened,
                                    session.failed)) {
            continue;
        }
        const auto timeControl = handlePlanetSurfaceInput(event, session.window, *session.inspector, requestedPose,
                                                          session.controls, session.navigation.opened);
        if (session.inspector->takeRetryGenerationRequested() &&
            session.navigation.sessionStage == PlanetSessionStage::Generating) {
            resetPlanetToOrigin(session, true);
            continue;
        }
        if (const auto visible = session.inspector->takePlanetSurfaceInspectorVisibilityChange()) {
            if (*visible && session.controls.lookCaptured) {
                session.controls.recaptureAfterInspection = true;
                session.controls.lookCaptured = false;
                session.controls.jump = false;
                SDL_SetWindowRelativeMouseMode(session.window, false);
            } else if (!*visible && std::exchange(session.controls.recaptureAfterInspection, false) &&
                       !session.navigation.opened) {
                session.controls.lookCaptured = SDL_SetWindowRelativeMouseMode(session.window, true);
            }
        }
        if (const auto action = session.inspector->takePlanetEventMapAction();
            action && (!session.computing || action->kind == PlanetEventMapAction::Kind::Focus) &&
            applyPlanetEventMapAction(
                *action, session.planetEvents, session.window, session.navigation, session.controls, session.explorer,
                planetSurfaceRadiusMeters,
                input::computeDrawableAspectRatio(session.viewport.pixelWidth, session.viewport.pixelHeight))) {
            if (!session.navigation.opened && session.navigation.sessionStage == PlanetSessionStage::ChooseLanding) {
                session.hasLanded = true;
                closeInspectorQuietly(*session.inspector);
            }
            if (session.navigation.opened) {
                keepGlobeCameraOutsideMoon(session.navigation.camera, session.astronomy.moon,
                                           planetSurfaceRadiusMeters);
            }
            session.teleport->cancel();
        }
        if (!session.controls.lookCaptured) {
            session.teleport->cancel();
        }
        if (std::exchange(session.controls.teleportRequested, false)) {
            session.teleport->request();
        }
        if (const auto mode = session.inspector->consumePendingOrbitalDiagnosticOverlayMode()) {
            if (*mode != session.navigation.mapMode) {
                session.navigation.mapMode = *mode;
                render::world::refreshPlanetSurfaceMapGradientOverlays(session.navigation.mapMode, session.surfaceMap);
                session.surfaceMap.visualRevision = session.nextSurfaceMapRevision++;
            }
        }
        if (const auto gridAction = session.inspector->takePlanetGridControlAction();
            gridAction && session.launchMode == PlanetLaunchMode::GenerationInspector) {
            if (gridAction->targetSubdivisionLevel &&
                *gridAction->targetSubdivisionLevel != session.navigation.globeSubdivisionLevel) {
                session.navigation.globeSubdivisionLevel = *gridAction->targetSubdivisionLevel;
                session.surfaceMap = buildActivePlanetSurfaceMap(session);
            }
            if (gridAction->toggleVoronoiGrid) {
                session.navigation.showRegionGrid = !session.navigation.showRegionGrid;
            }
            if (gridAction->toggleVectorOverlay) {
                session.navigation.showVectorOverlay = !session.navigation.showVectorOverlay;
            }
            if (gridAction->toggleEdgeOverlay) {
                session.navigation.showEdgeOverlay = !session.navigation.showEdgeOverlay;
            }
        }
        if (const auto step = session.inspector->takeImpactSeedStep()) {
            switchPlanetImpactSeed(session, *step);
            continue;
        }
        if (!wasLanded && session.hasLanded) {
            applyPlanetTimeControl(session, {TimeAction::Live});
        }
        queuePlanetSurfaceMotion(session, event, requestedPose);
        const bool allowTimeControl = (session.navigation.sessionStage != PlanetSessionStage::Generating &&
                                       session.navigation.sessionStage != PlanetSessionStage::ChooseLanding) ||
                                      (session.navigation.sessionStage == PlanetSessionStage::Generating &&
                                       session.failed && timeControl && timeControl->action == TimeAction::Reset);
        if (timeControl && allowTimeControl) {
            applyPlanetTimeControl(session, *timeControl);
        }
    }
}

} // namespace derivean::application
