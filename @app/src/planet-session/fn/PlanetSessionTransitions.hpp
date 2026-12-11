#pragma once

#include "input/schema/DesktopViewport.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_mouse.h>
#include <SDL3/SDL_video.h>

namespace derivean::application {

inline void closeInspectorQuietly(ui::DiagnosticHud& inspector) noexcept {
    if (inspector.planetSurfaceInspectorVisible()) {
        inspector.togglePlanetSurfaceInspector();
        static_cast<void>(inspector.takePlanetSurfaceInspectorVisibilityChange());
    }
}

inline void preparePlayerGenerationGlobe(SDL_Window* window, const input::DesktopViewport& viewport,
                                         ui::DiagnosticHud& inspector, SurfaceNavigation& navigation,
                                         PlanetSurfaceInput& controls, SurfaceTeleport& teleport,
                                         const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                         const simulation::astronomy::LunarOrbitState& lunarAstronomy,
                                         double radiusMeters, bool& hasLanded) {
    const float aspectRatio = input::computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight);
    hasLanded = false;
    navigation.opened = true;
    navigation.mapMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    navigation.pressedAt.reset();
    navigation.lastClickPositionPixels.reset();
    navigation.pickedSurfaceDirection.reset();
    navigation.landingConfirmedByAction = false;
    controls.lookCaptured = false;
    controls.recaptureAfterInspection = false;
    controls.teleportRequested = false;
    SDL_SetWindowRelativeMouseMode(window, false);
    teleport.cancel();
    closeInspectorQuietly(inspector);
    centerSurfaceNavigationOn(navigation.camera,
                              engine::surfaceExplorer::surfaceExplorerDirection(explorer, radiusMeters), aspectRatio);
    keepGlobeCameraOutsideMoon(navigation.camera, lunarAstronomy, radiusMeters);
}

inline void confirmPlanetLandingAtSite(SDL_Window* window, ui::DiagnosticHud& inspector, SurfaceNavigation& navigation,
                                       PlanetSurfaceInput& controls, SurfaceTeleport& teleport,
                                       engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                       bool& hasLanded) {
    const glm::dvec3 landingDirection = navigation.pickedSurfaceDirection.value_or(
        engine::surfaceExplorer::surfaceExplorerDirection(explorer, radiusMeters));
    explorer = engine::surfaceExplorer::relocateSurfaceExplorer(explorer, landingDirection, radiusMeters);
    hasLanded = true;
    navigation.opened = false;
    navigation.pressedAt.reset();
    navigation.lastClickPositionPixels.reset();
    navigation.pickedSurfaceDirection.reset();
    navigation.landingConfirmedByAction = false;
    controls.recaptureAfterInspection = false;
    closeInspectorQuietly(inspector);
    controls.lookCaptured = SDL_SetWindowRelativeMouseMode(window, true);
    teleport.cancel();
}

} // namespace derivean::application
