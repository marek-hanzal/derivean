// Cohesive 3D surface controls and in-game map test (315 lines): double-click landing, compact HUD altitude
// and planet-center radial distance telemetry, flight/look controls, 2:1 map teleport, and Home/Help overlays.
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <format>
#include <numbers>
#include <string>

namespace derivean::application::test {

bool verifySurfaceControlsAndMapInteractions(render::device::GraphicsDevice& graphics) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 640, 360, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 100U;
    configuration.targetStep = 0U;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }

    auto fail = [&](const char* message) {
        std::fprintf(stderr, "[surface-ui-test] %s\n", message);
        scene.releaseRenderResources();
        return false;
    };

    // 1. L and V keys are removed and must never enter 3D surface.
    sendKeyDown(desktop, SDLK_L);
    sendKeyDown(desktop, SDLK_V);
    if (scene.planet.surfaceActive()) {
        return fail("Removed L/V keys unexpectedly entered 3D surface.");
    }

    // 2. Single-click on globe inspects without landing; double-click lands directly in 3D surface.
    const auto orbitalViewport = desktop.planetViewport();
    const float centerX = static_cast<float>(orbitalViewport.x) + static_cast<float>(orbitalViewport.w) * 0.5f;
    const float centerY = static_cast<float>(orbitalViewport.y) + static_cast<float>(orbitalViewport.h) * 0.5f;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY, 1U, 100'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY, 1U, 120'000'000U);
    if (scene.planet.surfaceActive() || !scene.planet.view().selection.has_value()) {
        return fail("Single-click on orbital globe should inspect without landing.");
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY, 2U, 200'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY, 2U, 220'000'000U);
    if (!scene.planet.surfaceActive() || scene.planet.surfaceFlatMap() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Double-click on orbital globe failed to land cleanly in 3D surface.");
    }

    // 3. Compact 1st-person HUD: full-window viewport, no header/toolbar/timeline, crosshair + telemetry + grid ON.
    const auto surfaceViewport = desktop.planetViewport();
    auto computeRadialDistanceFromCenterMeters = [&]() {
        const auto status = scene.planet.read();
        const auto& surface = scene.planet.surfaceState();
        const double feetElevationMeters = engine::surfaceExplorer::hasActiveAbsoluteFlightElevation(surface.explorer)
                                               ? surface.explorer.absoluteFlightElevationMeters
                                               : (surface.groundElevationMeters + surface.explorer.altitudeMeters);
        return std::max(0.0, status.snapshot->reference.meanSurfaceRadiusMeters + feetElevationMeters);
    };
    const double groundedRadialDistanceMeters = computeRadialDistanceFromCenterMeters();
    const std::string expectedGroundedRadialToken = std::format("· R {:.3f} km", groundedRadialDistanceMeters * 1.0e-3);
    const std::string groundedTerrainStatus = desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML();
    if (surfaceViewport.y != 0 || surfaceViewport.h != 360 || surfaceViewport.w != 640 ||
        desktop.document()->GetElementById("header")->IsVisible(true) ||
        desktop.document()->GetElementById("timeline")->IsVisible(true) ||
        desktop.document()->GetElementById("navigation")->IsVisible(true) ||
        !desktop.document()->GetElementById("crosshair")->IsVisible(true) ||
        !desktop.document()->GetElementById("localTerrainStatus")->IsVisible(true) ||
        groundedTerrainStatus.find("Alt ") == std::string::npos ||
        groundedTerrainStatus.find(expectedGroundedRadialToken) == std::string::npos ||
        !scene.planet.surfaceState().showVoxelGrid) {
        return fail("Compact 1st-person 3D HUD or default voxelGrid=true contract violated.");
    }

    // 4. G toggles grid; F cycles 4 flashlight modes without toggling flight; D does not toggle daylight.
    const bool daylightBefore = scene.planet.view().daylight;
    if (!daylightBefore) {
        return fail("Expected solar daylight enabled by default when entering 3D surface.");
    }
    sendKeyDown(desktop, SDLK_G, SDL_KMOD_NONE, SDL_SCANCODE_G);
    sendKeyUp(desktop, SDLK_G, SDL_SCANCODE_G);
    sendKeyDown(desktop, SDLK_D, SDL_KMOD_NONE, SDL_SCANCODE_D);
    sendKeyUp(desktop, SDLK_D, SDL_SCANCODE_D);
    if (scene.planet.surfaceState().showVoxelGrid || scene.planet.view().daylight != daylightBefore) {
        return fail("G grid toggle failed or D unexpectedly toggled daylight in 3D surface.");
    }
    sendKeyDown(desktop, SDLK_G, SDL_KMOD_NONE, SDL_SCANCODE_G);
    sendKeyUp(desktop, SDLK_G, SDL_SCANCODE_G);
    // P toggles Live Day-Time playback (LIVE <-> PAUSED) cleanly in 3D surface mode.
    if (!scene.planet.surfaceState().liveTimePlaying) {
        return fail("Expected Live Day-Time enabled by default when entering 3D surface.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyUp(desktop, SDLK_P, SDL_SCANCODE_P);
    if (scene.planet.surfaceState().liveTimePlaying || !drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("PAUSED") == std::string::npos) {
        return fail("P did not pause Live Day-Time and display PAUSED in HUD.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyUp(desktop, SDLK_P, SDL_SCANCODE_P);
    if (!scene.planet.surfaceState().liveTimePlaying || !drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("LIVE") == std::string::npos) {
        return fail("Second P did not resume Live Day-Time and display LIVE in HUD.");
    }
    using render::world::SurfaceFlashlightMode;
    for (const auto expected : {SurfaceFlashlightMode::Pocket, SurfaceFlashlightMode::Searchlight,
                                SurfaceFlashlightMode::Flood, SurfaceFlashlightMode::Off}) {
        sendKeyDown(desktop, SDLK_F, SDL_KMOD_NONE, SDL_SCANCODE_F);
        sendKeyUp(desktop, SDLK_F, SDL_SCANCODE_F);
        if (scene.planet.surfaceState().flashlightMode != expected || scene.planet.surfaceState().explorer.flying) {
            return fail("F did not cycle the 4 flashlight modes cleanly without toggling flight.");
        }
        if (expected == SurfaceFlashlightMode::Searchlight) {
            if (!drawTestFrame(graphics, desktop, scene) ||
                desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("Light: Searchlight") ==
                    std::string::npos) {
                return fail("Compact HUD telemetry pill did not show active flashlight mode.");
            }
        }
    }

    // 5. Double-Space + hold 2nd Space enters flight AND immediately ascends continuously while Space stays held.
    sendKeyDown(desktop, SDLK_SPACE, SDL_KMOD_NONE, SDL_SCANCODE_SPACE, 1'000'000'000U);
    sendKeyUp(desktop, SDLK_SPACE, SDL_SCANCODE_SPACE, 1'060'000'000U);
    sendKeyDown(desktop, SDLK_SPACE, SDL_KMOD_NONE, SDL_SCANCODE_SPACE, 1'180'000'000U);
    if (!scene.planet.surfaceState().explorer.flying) {
        return fail("Double-Space failed to enter flight mode.");
    }
    const auto ascendMotion = desktop.consumeSurfaceMotion();
    if (ascendMotion.vertical <= 0.5) {
        return fail("Holding 2nd Space did not immediately produce upward vertical motion.");
    }
    if (!scene.planet.stepSurfaceMotion(ascendMotion, 0.25) ||
        scene.planet.surfaceState().explorer.altitudeMeters <= 1.0) {
        return fail("Holding 2nd Space did not immediately ascend in flight mode.");
    }
    sendKeyUp(desktop, SDLK_SPACE, SDL_SCANCODE_SPACE, 1'400'000'000U);
    if (!drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to redraw HUD after ascending in flight mode.");
    }
    const double flyingRadialDistanceMeters = computeRadialDistanceFromCenterMeters();
    const std::string expectedFlyingRadialToken = std::format("· R {:.3f} km", flyingRadialDistanceMeters * 1.0e-3);
    const std::string flyingTerrainStatus = desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML();
    if (flyingRadialDistanceMeters <= groundedRadialDistanceMeters + 1.0 ||
        flyingTerrainStatus.find("Alt ") == std::string::npos ||
        flyingTerrainStatus.find(expectedFlyingRadialToken) == std::string::npos) {
        return fail("Flying HUD status bar missing updated altitude or planet-center radial distance.");
    }

    // 6. Ctrl descends; Q/E/C are removed; wheel does not change speed; [/] change speed; right-drag removed.
    sendKeyDown(desktop, SDLK_LCTRL, SDL_KMOD_LCTRL, SDL_SCANCODE_LCTRL);
    const double controlKeyVertical = desktop.consumeSurfaceMotion().vertical;
    sendKeyUp(desktop, SDLK_LCTRL, SDL_SCANCODE_LCTRL);
    sendKeyDown(desktop, SDLK_E, SDL_KMOD_NONE, SDL_SCANCODE_E);
    sendKeyDown(desktop, SDLK_Q, SDL_KMOD_NONE, SDL_SCANCODE_Q);
    sendKeyDown(desktop, SDLK_C, SDL_KMOD_NONE, SDL_SCANCODE_C);
    const double removedVertical = desktop.consumeSurfaceMotion().vertical;
    sendKeyUp(desktop, SDLK_E, SDL_SCANCODE_E);
    sendKeyUp(desktop, SDLK_Q, SDL_SCANCODE_Q);
    sendKeyUp(desktop, SDLK_C, SDL_SCANCODE_C);
    const double speedBefore = scene.planet.surfaceState().cruiseMetersPerSecond;
    sendMouseWheel(desktop, 320.0f, 180.0f, 4.0f);
    const double speedAfterWheel = scene.planet.surfaceState().cruiseMetersPerSecond;
    sendKeyDown(desktop, SDLK_RIGHTBRACKET, SDL_KMOD_NONE, SDL_SCANCODE_RIGHTBRACKET);
    sendKeyUp(desktop, SDLK_RIGHTBRACKET, SDL_SCANCODE_RIGHTBRACKET);
    const double speedAfterBracket = scene.planet.surfaceState().cruiseMetersPerSecond;
    if (controlKeyVertical >= -0.5 || removedVertical != 0.0 || speedAfterWheel != speedBefore ||
        speedAfterBracket <= speedBefore) {
        return fail("Ctrl descend, removed Q/E/C/wheel, or [/] flight cruise speed check failed.");
    }

    // 7. Pointer-locked mouse look turns camera; right-drag look is removed; Double-Space turns flight OFF.
    const double yawBeforeLook = scene.planet.surfaceState().explorer.yawRadians;
    sendMouseMotion(desktop, 320.0f, 180.0f, 40.0f, -15.0f);
    if (std::abs(scene.planet.surfaceState().explorer.yawRadians - yawBeforeLook) < 0.05) {
        return fail("Pointer-locked 1st-person mouse look did not turn camera.");
    }
    desktop.releaseSurfacePointerLock();
    const double yawBeforeRightDrag = scene.planet.surfaceState().explorer.yawRadians;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_RIGHT, 320.0f, 180.0f);
    sendMouseMotion(desktop, 380.0f, 150.0f, 60.0f, -30.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_RIGHT, 380.0f, 150.0f);
    if (std::abs(scene.planet.surfaceState().explorer.yawRadians - yawBeforeRightDrag) > 1.0e-6) {
        return fail("Removed right-drag look unexpectedly turned 3D surface camera.");
    }
    sendKeyDown(desktop, SDLK_SPACE, SDL_KMOD_NONE, SDL_SCANCODE_SPACE, 2'000'000'000U);
    sendKeyUp(desktop, SDLK_SPACE, SDL_SCANCODE_SPACE, 2'050'000'000U);
    sendKeyDown(desktop, SDLK_SPACE, SDL_KMOD_NONE, SDL_SCANCODE_SPACE, 2'150'000'000U);
    sendKeyUp(desktop, SDLK_SPACE, SDL_SCANCODE_SPACE, 2'200'000'000U);
    if (scene.planet.surfaceState().explorer.flying) {
        return fail("Second Double-Space failed to turn flight OFF.");
    }

    // 8. Tab <-> Tab cycles 3D <-> last-used map projection (Globe when landing from Globe, Flat Map after P),
    //    with zero black void, wheel zoom, 1:1 pan, & double-click teleport.
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (!scene.planet.surfaceMapOverlayOpen() || scene.planet.view().flatMap || scene.planet.surfaceState().flatMap ||
        desktop.setupVisible() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Tab after landing from Orbital Globe did not reopen Globe map overlay.");
    }
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    if (!drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("mapMode")->GetInnerRML() != "Globe") {
        return fail("Inspector #mapMode label did not reflect active Globe map projection.");
    }
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (scene.planet.surfaceMapOverlayOpen() || !scene.planet.surfaceActive()) {
        return fail("Tab from Globe map overlay failed to return to 3D surface.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (!scene.planet.surfaceMapOverlayOpen() || scene.planet.view().flatMap) {
        return fail("Second Tab cycle failed to remember Globe projection.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    if (!scene.planet.surfaceFlatMap() || !scene.planet.surfaceState().flatMap || desktop.setupVisible() ||
        !drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("mapMode")->GetInnerRML() != "Flat map") {
        return fail("P inside Tab map overlay failed to switch to In-Game 2:1 Map.");
    }
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    if (!drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to close Inspector before 2:1 map interaction check.");
    }
    const auto mapViewport = desktop.planetViewport();
    const float aspectRatio = static_cast<float>(mapViewport.w) / static_cast<float>(std::max(1, mapViewport.h));
    const glm::vec2 initialMapScale =
        engine::camera::computeOrbitalFlatMapScale(aspectRatio, static_cast<float>(scene.planet.view().flatZoom));
    const double initialMaximumLatitude = (std::numbers::pi * 0.5) * (1.0 - 1.0 / std::max(initialMapScale.y, 1.0f));
    if (std::abs(scene.planet.view().flatZoom - 1.0) > 1.0e-5 || initialMapScale.x < 1.0f - 1.0e-5f ||
        initialMapScale.y < 1.0f - 1.0e-5f ||
        std::abs(scene.planet.view().flatCenterLatitudeRadians) > initialMaximumLatitude + 1.0e-5) {
        return fail("In-Game 2:1 cover Map did not open edge-to-edge with zero vertical black void.");
    }
    const float mapCenterX = static_cast<float>(mapViewport.x) + static_cast<float>(mapViewport.w) * 0.5f;
    const float mapCenterY = static_cast<float>(mapViewport.y) + static_cast<float>(mapViewport.h) * 0.5f;
    sendMouseWheel(desktop, mapCenterX, mapCenterY, 5.0f);
    const auto mapZoomed = scene.planet.view();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, mapCenterX, mapCenterY);
    sendMouseMotion(desktop, mapCenterX + 60.0f, mapCenterY + 35.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, mapCenterX + 60.0f, mapCenterY + 35.0f);
    const auto mapPanned = scene.planet.view();
    const glm::vec2 mapScale =
        engine::camera::computeOrbitalFlatMapScale(aspectRatio, static_cast<float>(mapPanned.flatZoom));
    const double maximumLatitude = (std::numbers::pi * 0.5) * (1.0 - 1.0 / std::max(mapScale.y, 1.0f));
    if (mapZoomed.flatZoom <= 1.4 ||
        (mapZoomed.flatCenterLongitudeRadians - mapPanned.flatCenterLongitudeRadians) < 0.04 ||
        (mapPanned.flatCenterLatitudeRadians - mapZoomed.flatCenterLatitudeRadians) < 0.03 ||
        std::abs(mapPanned.flatCenterLatitudeRadians) > maximumLatitude + 1.0e-4) {
        return fail("In-Game 2:1 Map drag-pan, wheel zoom, or latitude clamp failed.");
    }
    // Single-click inspects on 2:1 map without teleporting; Tab returns to 3D; Tab + double-click teleports to 3D.
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, mapCenterX + 50.0f, mapCenterY, 1U,
                    3'000'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, mapCenterX + 50.0f, mapCenterY, 1U,
                    3'020'000'000U);
    if (!scene.planet.surfaceFlatMap()) {
        return fail("Single-click on In-Game 2:1 Map unexpectedly teleported.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (scene.planet.surfaceFlatMap() || !scene.planet.surfaceActive()) {
        return fail("Tab from In-Game 2:1 Map failed to return to 3D surface.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (!scene.planet.surfaceFlatMap() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Second Tab failed to reopen In-Game 2:1 Map.");
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, mapCenterX + 40.0f, mapCenterY, 2U,
                    4'000'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, mapCenterX + 40.0f, mapCenterY, 2U,
                    4'020'000'000U);
    if (!scene.planet.surfaceActive() || scene.planet.surfaceFlatMap()) {
        return fail("Double-click on In-Game 2:1 Map failed to teleport back to 3D surface.");
    }

    // 9. Esc opens/closes Home Menu (never quits, never jumps to orbit); F1 toggles Help; disabled Load respected.
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    if (!desktop.running() || !scene.planet.surfaceActive() || !desktop.homeMenuVisible() ||
        !desktop.document()->GetElementById("pauseMenu")->IsVisible(true) ||
        !desktop.document()->GetElementById("menuLoadPlanet")->IsClassSet("inactive")) {
        return fail("Esc in 3D surface failed to open Home Menu cleanly with disabled Load state.");
    }
    sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1);
    if (!desktop.helpVisible() || !desktop.document()->GetElementById("guide")->IsVisible(true)) {
        return fail("F1 failed to open Help overlay.");
    }
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    if (desktop.helpVisible() || !desktop.homeMenuVisible()) {
        return fail("Esc from Help did not return cleanly to Home Menu.");
    }
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    if (desktop.homeMenuVisible() || !desktop.running() || !scene.planet.surfaceActive()) {
        return fail("Second Esc failed to close Home Menu and resume 1st-person cleanly.");
    }

    scene.releaseRenderResources();
    return true;
}

} // namespace derivean::application::test
