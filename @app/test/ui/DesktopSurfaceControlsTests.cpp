// Cohesive 3D surface controls and in-game map test (670 lines): Deep Time 3D landing lock + Sandbox unlock,
// double-click & button landing, compact HUD altitude and planet-center radial distance telemetry, flight/look
// controls, Day-Night speed presets decoupled from 1:1 player motion, Day-Time jump controls, 2:1 map teleport,
// Archive Browser modal guards, and Home/Help overlays.
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "desktop/fn/StepDesktopSurfaceMotion.hpp"
#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include "planet/service/PlanetControl.hpp"
#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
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
    const auto isolatedArchiveDirectory =
        std::filesystem::temp_directory_path() /
        std::format("derivean_surface_controls_storage_{}",
                    static_cast<long long>(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(isolatedArchiveDirectory);
    scene.planet.setStorageDirectoryOverride(isolatedArchiveDirectory);
    desktop.bindPlanet(scene.planet);

    auto cleanupStorage = [&]() {
        std::error_code removeError;
        std::filesystem::remove_all(isolatedArchiveDirectory, removeError);
    };

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 100U;
    configuration.targetStep = 0U;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        cleanupStorage();
        return false;
    }

    auto fail = [&](const char* message) {
        std::fprintf(stderr, "[surface-ui-test] %s\n", message);
        scene.releaseRenderResources();
        cleanupStorage();
        return false;
    };

    // 1. Incomplete Deep Time planet (step 0 / 100) locks 3D landing in HUD, disables #landSurface, refuses
    //    double-click with #feedback, and keeps L/V from entering 3D surface.
    auto* landSurfaceButton = desktop.document()->GetElementById("landSurface");
    auto* landSurfaceHint = desktop.document()->GetElementById("surfaceLandingHint");
    auto* feedbackBanner = desktop.document()->GetElementById("feedback");
    auto* feedbackText = desktop.document()->GetElementById("feedbackText");
    if (!landSurfaceButton || !landSurfaceButton->IsVisible(true) || !landSurfaceButton->IsClassSet("inactive") ||
        landSurfaceButton->IsClassSet("primary") ||
        landSurfaceButton->GetInnerRML().find("3D Locked") == std::string::npos || !landSurfaceHint ||
        !landSurfaceHint->IsVisible(true) || landSurfaceHint->GetInnerRML().find("4.568 Gyr") == std::string::npos) {
        return fail("Expected locked #landSurface button and forming hint during incomplete Deep Time.");
    }
    sendKeyDown(desktop, SDLK_L);
    sendKeyDown(desktop, SDLK_V);
    if (scene.planet.surfaceActive()) {
        return fail("Removed L/V keys unexpectedly entered 3D surface.");
    }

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
    if (scene.planet.surfaceActive() || !feedbackBanner || !feedbackBanner->IsVisible(true) || !feedbackText ||
        feedbackText->GetInnerRML().find("4.568 Gyr") == std::string::npos) {
        return fail("Double-click on incomplete Deep Time planet must stay in orbit and show locked #feedback.");
    }

    // 2. Sandbox planet (#597) unlocks 3D landing immediately: #landSurface becomes active primary 'Land 3D',
    //    clicking 'Land 3D' enters 3D surface cleanly, returning to orbit restores 'Land 3D', single-click inspects
    //    without landing, and double-click lands directly in 3D surface.
    if (!scene.planet.start(makeFastSandboxTestConfiguration(2U)) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to initialize Sandbox planet for unlocked 3D surface controls check.");
    }
    if (!landSurfaceButton->IsVisible(true) || landSurfaceButton->IsClassSet("inactive") ||
        !landSurfaceButton->IsClassSet("primary") || landSurfaceButton->GetInnerRML() != "Land 3D" ||
        landSurfaceHint->IsVisible(true)) {
        return fail("Expected unlocked primary 'Land 3D' #landSurface button on Sandbox planet.");
    }
    const auto landButtonBounds = readElementBoundsLogical(desktop, "landSurface");
    const float landButtonX = landButtonBounds.left + landButtonBounds.width * 0.5f;
    const float landButtonY = landButtonBounds.top + landButtonBounds.height * 0.5f;
    sendMouseMotion(desktop, landButtonX, landButtonY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, landButtonX, landButtonY, 1U, 260'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, landButtonX, landButtonY, 1U, 270'000'000U);
    if (!scene.planet.surfaceActive() || !scene.planet.leaveLocalSurface().has_value() ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Clicking unlocked #landSurface button failed to enter 3D surface and return to orbit.");
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY, 1U, 300'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY, 1U, 320'000'000U);
    if (scene.planet.surfaceActive() || !scene.planet.view().selection.has_value()) {
        return fail("Single-click on Sandbox orbital globe should inspect without landing.");
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY, 2U, 400'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY, 2U, 420'000'000U);
    if (!scene.planet.surfaceActive() || scene.planet.surfaceFlatMap() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Double-click on Sandbox orbital globe failed to land cleanly in 3D surface.");
    }

    // 3. Compact 1st-person HUD: full-window viewport, no header/toolbar/timeline, crosshair + telemetry.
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
        desktop.document()->GetElementById("header") != nullptr ||
        desktop.document()->GetElementById("timeline")->IsVisible(true) ||
        desktop.document()->GetElementById("navigation")->IsVisible(true) ||
        desktop.document()->GetElementById("surfaceLandingControls")->IsVisible(true) ||
        desktop.document()->GetElementById("shortcutStrip")->IsVisible(true) ||
        !desktop.document()->GetElementById("crosshair")->IsVisible(true) ||
        !desktop.document()->GetElementById("localTerrainStatus")->IsVisible(true) ||
        groundedTerrainStatus.find("Alt ") == std::string::npos ||
        groundedTerrainStatus.find(expectedGroundedRadialToken) == std::string::npos) {
        return fail("Compact 1st-person 3D HUD contract violated.");
    }

    // 4. F cycles 4 flashlight modes without toggling flight; D does not toggle daylight.
    const bool daylightBefore = scene.planet.view().daylight;
    if (!daylightBefore) {
        return fail("Expected solar daylight enabled by default when entering 3D surface.");
    }
    sendKeyDown(desktop, SDLK_D, SDL_KMOD_NONE, SDL_SCANCODE_D);
    sendKeyUp(desktop, SDLK_D, SDL_SCANCODE_D);
    if (scene.planet.view().daylight != daylightBefore) {
        return fail("D unexpectedly toggled daylight in 3D surface.");
    }
    // O is unbound in 3D surface mode and must never disable water rendering or display WATER OFF in HUD.
    sendKeyDown(desktop, SDLK_O, SDL_KMOD_NONE, SDL_SCANCODE_O);
    sendKeyUp(desktop, SDLK_O, SDL_SCANCODE_O);
    if (!drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("WATER OFF") !=
            std::string::npos) {
        return fail("O unexpectedly changed HUD status or showed WATER OFF in 3D surface.");
    }
    // P toggles Live Day-Time playback (LIVE 30x <-> PAUSED) cleanly in 3D surface mode, and 0-4 / - = / HUD chips
    // switch Day-Night speed presets (Pause, 1x, 30x default, 120x, 600x) decoupled from 1:1 player physics.
    using engine::liveSurfaceTime::DayNightTimeScalePreset;
    if (!scene.planet.surfaceState().liveTimePlaying ||
        scene.planet.surfaceState().dayNightTimeScalePreset != DayNightTimeScalePreset::DefaultAccelerated) {
        return fail("Expected Live Day-Time enabled at 30x default when entering 3D surface.");
    }
    const auto clockPillBounds = readElementBoundsLogical(desktop, "planetaryClockPill");
    const auto timeScaleBarBounds = readElementBoundsLogical(desktop, "surfaceTimeScaleControls");
    if (!desktop.document()->GetElementById("surfaceTimeScaleControls")->IsVisible(true) ||
        !desktop.document()->GetElementById("surfaceTimeScale_30x")->IsClassSet("chosen") ||
        timeScaleBarBounds.left < clockPillBounds.left + clockPillBounds.width + 2.0f) {
        return fail("Top-right #surfaceTimeScaleControls missing, wrong default highlight, or overlapping clock pill.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyUp(desktop, SDLK_P, SDL_SCANCODE_P);
    if (scene.planet.surfaceState().liveTimePlaying ||
        scene.planet.surfaceState().dayNightTimeScalePreset != DayNightTimeScalePreset::Paused ||
        !drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("PAUSED") == std::string::npos ||
        !desktop.document()->GetElementById("surfaceTimeScale_paused")->IsClassSet("chosen")) {
        return fail("P did not pause Live Day-Time and display PAUSED in HUD.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyUp(desktop, SDLK_P, SDL_SCANCODE_P);
    if (!scene.planet.surfaceState().liveTimePlaying ||
        scene.planet.surfaceState().dayNightTimeScalePreset != DayNightTimeScalePreset::DefaultAccelerated ||
        !drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("LIVE 30×") == std::string::npos ||
        desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("T +15m") == std::string::npos) {
        return fail("Second P did not resume Live Day-Time at 30x and display LIVE 30x · T +15m in HUD.");
    }
    // 4a. Direct keys 0-4 (verified via physical scancodes for Czech/non-US layouts) and - / = step speeds;
    //     P remembers the chosen playing preset (120x) across pause/resume; clicking HUD chip sets 600x.
    sendKeyDown(desktop, SDLK_UNKNOWN, SDL_KMOD_NONE, SDL_SCANCODE_3);
    sendKeyUp(desktop, SDLK_UNKNOWN, SDL_SCANCODE_3);
    if (scene.planet.surfaceState().dayNightTimeScalePreset != DayNightTimeScalePreset::Fast) {
        return fail("Physical key 3 scancode did not switch Day-Night speed to 120x.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyUp(desktop, SDLK_P, SDL_SCANCODE_P);
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyUp(desktop, SDLK_P, SDL_SCANCODE_P);
    if (scene.planet.surfaceState().dayNightTimeScalePreset != DayNightTimeScalePreset::Fast) {
        return fail("P pause/resume cycle failed to restore remembered 120x Day-Night preset.");
    }
    sendKeyDown(desktop, SDLK_MINUS, SDL_KMOD_NONE, SDL_SCANCODE_MINUS);
    sendKeyUp(desktop, SDLK_MINUS, SDL_SCANCODE_MINUS);
    sendKeyDown(desktop, SDLK_MINUS, SDL_KMOD_NONE, SDL_SCANCODE_MINUS);
    sendKeyUp(desktop, SDLK_MINUS, SDL_SCANCODE_MINUS);
    if (scene.planet.surfaceState().dayNightTimeScalePreset != DayNightTimeScalePreset::RealTime) {
        return fail("Minus key did not step Day-Night speed down from 120x -> 30x -> 1x.");
    }
    sendKeyDown(desktop, SDLK_EQUALS, SDL_KMOD_NONE, SDL_SCANCODE_EQUALS);
    sendKeyUp(desktop, SDLK_EQUALS, SDL_SCANCODE_EQUALS);
    sendKeyDown(desktop, SDLK_EQUALS, SDL_KMOD_NONE, SDL_SCANCODE_EQUALS);
    sendKeyUp(desktop, SDLK_EQUALS, SDL_SCANCODE_EQUALS);
    sendKeyDown(desktop, SDLK_EQUALS, SDL_KMOD_NONE, SDL_SCANCODE_EQUALS);
    sendKeyUp(desktop, SDLK_EQUALS, SDL_SCANCODE_EQUALS);
    if (scene.planet.surfaceState().dayNightTimeScalePreset != DayNightTimeScalePreset::TimeLapse ||
        !drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("LIVE 600×") ==
            std::string::npos ||
        !desktop.document()->GetElementById("surfaceTimeScale_600x")->IsClassSet("chosen")) {
        return fail("Equals key did not step Day-Night speed up to 600x time-lapse.");
    }
    // Click #surfaceTimeScale_30x button when pointer is unlocked and verify button activation works cleanly.
    desktop.releaseSurfacePointerLock();
    const auto thirtyTimesBounds = readElementBoundsLogical(desktop, "surfaceTimeScale_30x");
    const float thirtyTimesX = thirtyTimesBounds.left + thirtyTimesBounds.width * 0.5f;
    const float thirtyTimesY = thirtyTimesBounds.top + thirtyTimesBounds.height * 0.5f;
    sendMouseMotion(desktop, thirtyTimesX, thirtyTimesY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, thirtyTimesX, thirtyTimesY, 1U,
                    500'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, thirtyTimesX, thirtyTimesY, 1U, 520'000'000U);
    if (scene.planet.surfaceState().dayNightTimeScalePreset != DayNightTimeScalePreset::DefaultAccelerated ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Clicking #surfaceTimeScale_30x button failed to restore 30x default speed.");
    }
    desktop.acquireSurfacePointerLock(true);
    // 4b. , / . cycle 3D Day-Time jump presets [1m, 5m, 10m, 15m, 30m, 1h, 6h] with clamping; T auto-enters Day-Time
    //     and advances authoritative Day-Time by the selected jump (carrying localElapsedSeconds cleanly).
    for (const std::size_t expectedIndex : {2U, 1U, 0U, 0U}) {
        sendKeyDown(desktop, SDLK_COMMA, SDL_KMOD_NONE, SDL_SCANCODE_COMMA);
        sendKeyUp(desktop, SDLK_COMMA, SDL_SCANCODE_COMMA);
        if (scene.planet.surfaceState().dayTimeJumpPresetIndex != expectedIndex) {
            return fail("Comma did not step down / clamp 3D Day-Time jump preset.");
        }
    }
    for (const std::size_t expectedIndex : {1U, 2U, 3U, 4U, 5U, 6U, 6U}) {
        sendKeyDown(desktop, SDLK_PERIOD, SDL_KMOD_NONE, SDL_SCANCODE_PERIOD);
        sendKeyUp(desktop, SDLK_PERIOD, SDL_SCANCODE_PERIOD);
        if (scene.planet.surfaceState().dayTimeJumpPresetIndex != expectedIndex) {
            return fail("Period did not step up / clamp 3D Day-Time jump preset.");
        }
    }
    if (!drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("localTerrainStatus")->GetInnerRML().find("T +6h") == std::string::npos) {
        return fail("Compact HUD pill did not display updated T +6h Day-Time jump preset.");
    }
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    if (!drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("readings")->GetInnerRML().find("Surface Explorer") != std::string::npos) {
        return fail("Removed Surface Explorer section unexpectedly appeared in Inspector.");
    }
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    // Negative modifier (Ctrl/Cmd) and key-repeat checks for , / . / T in 3D surface mode.
    const auto beforeBlockedShortcutSnapshot = scene.planet.read().snapshot;
    for (const SDL_Keymod blockedModifier : {SDL_KMOD_LCTRL, SDL_KMOD_LGUI}) {
        sendKeyDown(desktop, SDLK_COMMA, blockedModifier, SDL_SCANCODE_COMMA);
        sendKeyUp(desktop, SDLK_COMMA, SDL_SCANCODE_COMMA);
        sendKeyDown(desktop, SDLK_PERIOD, blockedModifier, SDL_SCANCODE_PERIOD);
        sendKeyUp(desktop, SDLK_PERIOD, SDL_SCANCODE_PERIOD);
        sendKeyDown(desktop, SDLK_T, blockedModifier, SDL_SCANCODE_T);
        sendKeyUp(desktop, SDLK_T, SDL_SCANCODE_T);
    }
    sendKeyDown(desktop, SDLK_COMMA, SDL_KMOD_NONE, SDL_SCANCODE_COMMA, 0U, true);
    sendKeyDown(desktop, SDLK_PERIOD, SDL_KMOD_NONE, SDL_SCANCODE_PERIOD, 0U, true);
    sendKeyDown(desktop, SDLK_T, SDL_KMOD_NONE, SDL_SCANCODE_T, 0U, true);
    const auto afterBlockedShortcutSnapshot = scene.planet.read().snapshot;
    if (scene.planet.surfaceState().dayTimeJumpPresetIndex != 6U || !beforeBlockedShortcutSnapshot ||
        !afterBlockedShortcutSnapshot ||
        afterBlockedShortcutSnapshot->sample->time != beforeBlockedShortcutSnapshot->sample->time) {
        return fail("Modifier-guarded (Ctrl/Cmd) or repeat , / . / T unexpectedly changed preset or planet clock.");
    }
    // Step back from 6h (6) -> 1h (5) -> 30m (4) -> 15m (3), carry +1.25 s local time, press T from Deep-Time.
    for (int stepBack = 0; stepBack < 3; ++stepBack) {
        sendKeyDown(desktop, SDLK_COMMA, SDL_KMOD_NONE, SDL_SCANCODE_COMMA);
        sendKeyUp(desktop, SDLK_COMMA, SDL_SCANCODE_COMMA);
    }
    if (!scene.planet.stepSurfaceLiveTime(1.25)) {
        return fail("stepSurfaceLiveTime(1.25) failed before 3D Day-Time jump.");
    }
    const auto waitSurfaceTimeTransition = [&](const char* failureLabel) -> bool {
        const auto transitionDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(15);
        while (scene.planet.hasPendingSurfaceTimeTransition() &&
               std::chrono::steady_clock::now() < transitionDeadline) {
            static_cast<void>(scene.planet.pollBackgroundState());
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
        static_cast<void>(scene.planet.pollBackgroundState());
        if (scene.planet.hasPendingSurfaceTimeTransition()) {
            return fail(failureLabel);
        }
        return true;
    };
    const auto beforeFirstJumpSnapshot = scene.planet.read().snapshot;
    if (!beforeFirstJumpSnapshot ||
        beforeFirstJumpSnapshot->sample->time.mode != simulation::time::TimeMode::DeepTime) {
        return fail("Expected planet in Deep-Time before first 3D T jump.");
    }
    sendKeyDown(desktop, SDLK_T, SDL_KMOD_NONE, SDL_SCANCODE_T);
    sendKeyUp(desktop, SDLK_T, SDL_SCANCODE_T);
    if (!waitSurfaceTimeTransition("Timed out waiting for async Day-Time jump after first T.")) {
        return false;
    }
    const auto afterFirstJumpSnapshot = scene.planet.read().snapshot;
    if (!afterFirstJumpSnapshot || afterFirstJumpSnapshot->sample->time.mode != simulation::time::TimeMode::DayTime ||
        (afterFirstJumpSnapshot->sample->time.elapsedSeconds - beforeFirstJumpSnapshot->sample->time.elapsedSeconds) !=
            simulation::time::ExactSeconds{901} ||
        std::abs(scene.planet.surfaceState().localElapsedSeconds - 0.25) > 1.0e-4 ||
        scene.planet.surfaceState().seismicCameraDisplacementChartMeters != glm::dvec3{0.0, 0.0, 0.0}) {
        return fail("T in 3D failed to auto-enter Day-Time, carry 1.25s local elapsed time, and jump +15m.");
    }
    // Step +1.50 s (total localElapsedSeconds = 1.75 s -> 0.75 s > 0.25 s async catch-up threshold), pause with P,
    // step preset 15m -> 30m -> 1h, press T again: advances +3601s, keeps 0.75s remainder, and stays PAUSED.
    if (!scene.planet.stepSurfaceLiveTime(1.50)) {
        return fail("stepSurfaceLiveTime(1.50) failed before paused 3D Day-Time jump.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyUp(desktop, SDLK_P, SDL_SCANCODE_P);
    sendKeyDown(desktop, SDLK_PERIOD, SDL_KMOD_NONE, SDL_SCANCODE_PERIOD);
    sendKeyUp(desktop, SDLK_PERIOD, SDL_SCANCODE_PERIOD);
    sendKeyDown(desktop, SDLK_PERIOD, SDL_KMOD_NONE, SDL_SCANCODE_PERIOD);
    sendKeyUp(desktop, SDLK_PERIOD, SDL_SCANCODE_PERIOD);
    sendKeyDown(desktop, SDLK_T, SDL_KMOD_NONE, SDL_SCANCODE_T);
    sendKeyUp(desktop, SDLK_T, SDL_SCANCODE_T);
    if (!waitSurfaceTimeTransition("Timed out waiting for async Day-Time jump while paused.")) {
        return false;
    }
    const auto catchUpDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    while (scene.planet.surfaceFlowCatchUpPending() && std::chrono::steady_clock::now() < catchUpDeadline) {
        static_cast<void>(scene.planet.pollBackgroundState());
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    static_cast<void>(scene.planet.pollBackgroundState());
    const auto afterSecondJumpSnapshot = scene.planet.read().snapshot;
    if (!afterSecondJumpSnapshot || scene.planet.surfaceState().liveTimePlaying ||
        scene.planet.surfaceFlowCatchUpPending() ||
        (afterSecondJumpSnapshot->sample->time.elapsedSeconds - afterFirstJumpSnapshot->sample->time.elapsedSeconds) !=
            simulation::time::ExactSeconds{3601} ||
        std::abs(scene.planet.surfaceState().localElapsedSeconds - 0.75) > 1.0e-4) {
        return fail(
            "Second T jump while paused failed to advance +1h+1s cleanly while keeping 0.75s remainder paused.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyUp(desktop, SDLK_P, SDL_SCANCODE_P);
    // Open Tab map overlay and confirm T still toggles Day-Time -> Deep-Time instead of jumping 3D time.
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (!scene.planet.surfaceMapOverlayOpen() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to open Tab map overlay to test T mode toggle.");
    }
    // Key-repeat D/G/Space/T held across Tab from 3D strafe/flight must never flip orbital map toggles or time mode.
    const bool mapDaylightBeforeRepeat = scene.planet.view().daylight;
    const bool mapGridBeforeRepeat = scene.planet.view().showGrid;
    const auto mapPhaseBeforeRepeat = scene.planet.read().phase;
    const auto mapTimeModeBeforeRepeat = scene.planet.read().snapshot->sample->time.mode;
    sendKeyDown(desktop, SDLK_D, SDL_KMOD_NONE, SDL_SCANCODE_D, 0U, true);
    sendKeyDown(desktop, SDLK_G, SDL_KMOD_NONE, SDL_SCANCODE_G, 0U, true);
    sendKeyDown(desktop, SDLK_SPACE, SDL_KMOD_NONE, SDL_SCANCODE_SPACE, 0U, true);
    sendKeyDown(desktop, SDLK_T, SDL_KMOD_NONE, SDL_SCANCODE_T, 0U, true);
    const auto mapStatusAfterRepeat = scene.planet.read();
    if (scene.planet.view().daylight != mapDaylightBeforeRepeat ||
        scene.planet.view().showGrid != mapGridBeforeRepeat || mapStatusAfterRepeat.phase != mapPhaseBeforeRepeat ||
        !mapStatusAfterRepeat.snapshot || mapStatusAfterRepeat.snapshot->sample->time.mode != mapTimeModeBeforeRepeat) {
        return fail("Key-repeat D, G, Space, or T unexpectedly toggled map controls in Tab map overlay.");
    }
    sendKeyDown(desktop, SDLK_T, SDL_KMOD_NONE, SDL_SCANCODE_T);
    sendKeyUp(desktop, SDLK_T, SDL_SCANCODE_T);
    if (!waitPlanetReady(scene.planet)) {
        return fail("Timed out waiting for T in Tab map overlay to return to Deep-Time.");
    }
    const auto returnedDeepTimeSnapshot = scene.planet.read().snapshot;
    if (!returnedDeepTimeSnapshot ||
        returnedDeepTimeSnapshot->sample->time.mode != simulation::time::TimeMode::DeepTime) {
        return fail("T inside Tab map overlay did not toggle Day-Time back to Deep-Time.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (scene.planet.surfaceMapOverlayOpen() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to return to 3D surface after Tab map T mode toggle.");
    }
    // 4c. Step 0.05 s wall-clock via stepDesktopSurfaceMotion at 600x: astronomical time advances +30 s while local
    //     physics advances +0.05 s; pausing with key 0 freezes astronomical and local surface time completely while
    //     player WASD locomotion still steps 1:1 in real-time; top-right speed pill never overlaps #planetaryClockPill.
    sendKeyDown(desktop, SDLK_4, SDL_KMOD_NONE, SDL_SCANCODE_4);
    sendKeyUp(desktop, SDLK_4, SDL_SCANCODE_4);
    const double astronomicalBeforeTimeLapse = scene.planet.surfaceState().localElapsedSeconds;
    const double localPhysicsBeforeTimeLapse = scene.planet.surfaceState().localSurfacePhysicsElapsedSeconds;
    if (!stepDesktopSurfaceMotion(scene, desktop, 0.05) ||
        std::abs((scene.planet.surfaceState().localElapsedSeconds - astronomicalBeforeTimeLapse) - 30.0) > 1.0e-6 ||
        std::abs((scene.planet.surfaceState().localSurfacePhysicsElapsedSeconds - localPhysicsBeforeTimeLapse) - 0.05) >
            1.0e-6) {
        return fail("stepDesktopSurfaceMotion at 600x did not advance astronomical +30 s and local physics +0.05 s.");
    }
    sendKeyDown(desktop, SDLK_0, SDL_KMOD_NONE, SDL_SCANCODE_0);
    sendKeyUp(desktop, SDLK_0, SDL_SCANCODE_0);
    const double astronomicalWhilePaused = scene.planet.surfaceState().localElapsedSeconds;
    const double localPhysicsWhilePaused = scene.planet.surfaceState().localSurfacePhysicsElapsedSeconds;
    const glm::dvec2 explorerPositionBeforePausedWalk = scene.planet.surfaceState().explorer.chartMeters;
    sendKeyDown(desktop, SDLK_W, SDL_KMOD_NONE, SDL_SCANCODE_W);
    const bool pausedWalkStepped = stepDesktopSurfaceMotion(scene, desktop, 0.05);
    sendKeyUp(desktop, SDLK_W, SDL_SCANCODE_W);
    const double pausedWalkDistanceMeters =
        glm::length(scene.planet.surfaceState().explorer.chartMeters - explorerPositionBeforePausedWalk);
    if (!pausedWalkStepped || !(pausedWalkDistanceMeters > 0.05) ||
        scene.planet.surfaceState().localElapsedSeconds != astronomicalWhilePaused ||
        scene.planet.surfaceState().localSurfacePhysicsElapsedSeconds != localPhysicsWhilePaused) {
        return fail("Key 0 (Pause) failed to freeze world time while keeping 1:1 WASD player locomotion active.");
    }
    if (!drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed redrawing HUD after paused walk check.");
    }
    const auto postPauseClockPillBounds = readElementBoundsLogical(desktop, "planetaryClockPill");
    const auto timeScaleControlsBounds = readElementBoundsLogical(desktop, "surfaceTimeScaleControls");
    if (postPauseClockPillBounds.left + postPauseClockPillBounds.width > timeScaleControlsBounds.left) {
        return fail("Top-right #surfaceTimeScaleControls overlapped centered #planetaryClockPill.");
    }
    sendKeyDown(desktop, SDLK_2, SDL_KMOD_NONE, SDL_SCANCODE_2);
    sendKeyUp(desktop, SDLK_2, SDL_SCANCODE_2);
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
    // Measure grounded radial distance right before ascending so Deep-Time thermal contraction in step 4 does not
    // pollute the flight-ascent delta check.
    const double preAscendRadialDistanceMeters = computeRadialDistanceFromCenterMeters();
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
    if (flyingRadialDistanceMeters <= preAscendRadialDistanceMeters + 1.0 ||
        flyingTerrainStatus.find("Alt ") == std::string::npos ||
        flyingTerrainStatus.find(expectedFlyingRadialToken) == std::string::npos) {
        return fail("Flying HUD status bar missing updated altitude or planet-center radial distance.");
    }

    // 6. Ctrl descends; Q/E/C are removed; wheel and [/] adjust cruise speed; right-drag removed.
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
    sendMouseWheel(desktop, 320.0f, 180.0f, 2.0f);
    const double speedAfterWheel = scene.planet.surfaceState().cruiseMetersPerSecond;
    sendKeyDown(desktop, SDLK_RIGHTBRACKET, SDL_KMOD_NONE, SDL_SCANCODE_RIGHTBRACKET);
    sendKeyUp(desktop, SDLK_RIGHTBRACKET, SDL_SCANCODE_RIGHTBRACKET);
    const double speedAfterBracket = scene.planet.surfaceState().cruiseMetersPerSecond;
    if (controlKeyVertical >= -0.5 || removedVertical != 0.0 || speedAfterWheel <= speedBefore ||
        speedAfterBracket <= speedAfterWheel) {
        return fail("Ctrl descend, removed Q/E/C, wheel cruise speed, or [/] flight cruise speed check failed.");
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
    if (desktop.document()->GetElementById("globeMode") != nullptr ||
        desktop.document()->GetElementById("mapMode") != nullptr ||
        desktop.document()->GetElementById("landSurface")->GetInnerRML() != "Return to 3D" ||
        desktop.document()->GetElementById("shortcutStrip")->GetInnerRML().find("P Flat Map") == std::string::npos) {
        return fail("Expected removed Inspector mode toggles, Return to 3D button, and active Globe shortcut hint.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (scene.planet.surfaceMapOverlayOpen() || !scene.planet.surfaceActive()) {
        return fail("Tab from Globe map overlay failed to return to 3D surface.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (!scene.planet.surfaceMapOverlayOpen() || scene.planet.view().flatMap) {
        return fail("Second Tab cycle failed to remember Globe projection.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    if (!scene.planet.surfaceFlatMap() || !scene.planet.surfaceState().flatMap || desktop.setupVisible() ||
        !drawTestFrame(graphics, desktop, scene) ||
        desktop.document()->GetElementById("shortcutStrip")->GetInnerRML().find("P Globe") == std::string::npos) {
        return fail("P inside Tab map overlay failed to switch to In-Game 2:1 Map.");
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

    // 10. Archive Browser modal in 3D surface mode blocks WASD, Tab, I, and surface pointer-look cleanly.
    if (!scene.planet.savePlanet().has_value() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to save archive before Archive Browser modal guard test.");
    }
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    const auto loadMenuBounds = readElementBoundsLogical(desktop, "menuLoadPlanet");
    sendMouseMotion(desktop, loadMenuBounds.left + loadMenuBounds.width * 0.5f,
                    loadMenuBounds.top + loadMenuBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT,
                    loadMenuBounds.left + loadMenuBounds.width * 0.5f,
                    loadMenuBounds.top + loadMenuBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT,
                    loadMenuBounds.left + loadMenuBounds.width * 0.5f,
                    loadMenuBounds.top + loadMenuBounds.height * 0.5f);
    if (!desktop.archiveBrowserVisible() || !desktop.hasBlockingModalOpen()) {
        return fail("Clicking #menuLoadPlanet failed to open Archive Browser modal.");
    }
    const double yawBeforeModal = scene.planet.surfaceState().explorer.yawRadians;
    sendKeyDown(desktop, SDLK_W, SDL_KMOD_NONE, SDL_SCANCODE_W);
    const auto blockedMotion = desktop.consumeSurfaceMotion();
    sendKeyUp(desktop, SDLK_W, SDL_SCANCODE_W);
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    sendMouseMotion(desktop, 320.0f, 180.0f, 40.0f, -15.0f);
    if (blockedMotion.forward != 0.0 || scene.planet.surfaceMapOverlayOpen() ||
        scene.planet.surfaceInspectorVisible() ||
        std::abs(scene.planet.surfaceState().explorer.yawRadians - yawBeforeModal) > 1.0e-6) {
        return fail("Archive Browser modal failed to block 3D WASD, Tab, I, or mouse look.");
    }
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    if (desktop.archiveBrowserVisible() || desktop.hasBlockingModalOpen()) {
        return fail("Esc did not close Archive Browser modal cleanly.");
    }

    scene.releaseRenderResources();
    cleanupStorage();
    return true;
}

} // namespace derivean::application::test
