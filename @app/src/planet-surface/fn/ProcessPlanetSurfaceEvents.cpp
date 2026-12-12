#include "planet-surface/fn/ProcessPlanetSurfaceEvents.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-event-navigation/fn/ApplyPlanetEventMapAction.hpp"
#include "planet-session/fn/PlanetSessionInputGuard.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-eclipse-look/fn/LookTowardEclipse.hpp"

#include <utility>

namespace derivean::application {

namespace {

using TimeAction = orbit::DesktopTimeControl::Action;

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
        if (handleHudVisibility(event, *session.inspector)) {
            continue;
        }
        const double radiusMeters = session.planetState.grid->planetRadiusMeters;
        const bool wasLanded = session.hasLanded;
        auto requestedPose = requestedSurfacePose(session);
        if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_E && !event.key.repeat &&
            !session.navigation.opened) {
            if (lookTowardEclipse(requestedPose, readPlanetSurfaceSky(session), radiusMeters)) {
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
                                    session.controls, session.explorer, radiusMeters, !session.advancing)) {
            if (session.navigation.opened) {
                keepGlobeCameraOutsideMoon(session.navigation.camera, session.planetState.astronomy.moon, radiusMeters);
            }
            if (session.navigation.opened || !session.controls.lookCaptured) {
                session.teleport->cancel();
            }
            if (std::exchange(session.navigation.landingConfirmedByAction, false)) {
                confirmPlanetLandingAtSite(session.window, *session.inspector, session.navigation, session.controls,
                                           *session.teleport, session.explorer, radiusMeters, session.hasLanded);
                placePlayerAtCurrentTime(session);
                requestedPose = session.explorer;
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
            static_cast<void>(resetPlanetToOrigin(session, session.planetState.configuration, true));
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
            action && (!session.advancing || action->kind == PlanetEventMapAction::Kind::Focus) &&
            applyPlanetEventMapAction(
                *action, session.planetEvents, session.window, session.navigation, session.controls, session.explorer,
                radiusMeters,
                input::computeDrawableAspectRatio(session.viewport.pixelWidth, session.viewport.pixelHeight))) {
            placePlayerAtCurrentTime(session);
            requestedPose = session.explorer;
            if (!session.navigation.opened && session.navigation.sessionStage == PlanetSessionStage::ChooseLanding) {
                session.hasLanded = true;
                closeInspectorQuietly(*session.inspector);
            }
            if (session.navigation.opened) {
                keepGlobeCameraOutsideMoon(session.navigation.camera, session.planetState.astronomy.moon, radiusMeters);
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
            // Depth zero owns the first clearance interval. A button click opens the first interior slice.
            if (*mode == engine::camera::OrbitalDiagnosticOverlayMode::SpecificEnthalpy &&
                session.surfaceMap.volumeDepthMeters == 0. &&
                !moveVolumeSlice(session, ui::PlanetGridControlAction::Depth::Inward)) {
                SDL_LogError(SDL_LOG_CATEGORY_APPLICATION, "Could not select the first interior volume.");
            }
            setPlanetLayer(session, *mode);
        }
        const auto gridAction = session.inspector->takePlanetGridControlAction();
        if (gridAction && gridAction->depth) {
            if (!moveVolumeSlice(session, *gridAction->depth)) {
                SDL_LogError(SDL_LOG_CATEGORY_APPLICATION, "Could not display the requested world volume slice.");
            }
        } else if (gridAction && session.launchMode == PlanetLaunchMode::GenerationInspector) {
            if (gridAction->targetPanelWidth &&
                *gridAction->targetPanelWidth != session.planetState.configuration.panelWidth) {
                auto configuration = session.planetState.configuration;
                configuration.panelWidth = *gridAction->targetPanelWidth;
                static_cast<void>(resetPlanetToOrigin(session, configuration, false));
                continue;
            }
            if (gridAction->toggleGrid) {
                session.navigation.showRegionGrid = !session.navigation.showRegionGrid;
            }
        }
        if (const auto step = session.inspector->takePlanetSeedStep()) {
            auto configuration = session.planetState.configuration;
            if (*step == PlanetSeedStep::Next) {
                ++configuration.seed;
            } else {
                --configuration.seed;
            }
            static_cast<void>(resetPlanetToOrigin(session, configuration, false));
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
