// Cohesive UI interaction tests (~315 lines): clean Home layout, compact orbital chrome, free 360-degree pole-crossing
// trackball drag, Reset framing, jittered single-click dispatch, and 2:1 flat map pan/zoom.
#include "GpuContractTests.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include "planet/service/PlanetControl.hpp"
#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <format>
#include <numbers>
#include <utility>

namespace derivean::application::test {
namespace {

bool checkSingleClickAndDrag(render::device::GraphicsDevice& graphics) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 640, 360, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    const auto isolatedStoragePath =
        std::filesystem::temp_directory_path() /
        std::format("derivean_ui_interaction_storage_{}",
                    static_cast<long long>(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(isolatedStoragePath);
    scene.planet.setStorageDirectoryOverride(isolatedStoragePath);
    desktop.bindPlanet(scene.planet);
    if (!drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        std::error_code removeError;
        std::filesystem::remove_all(isolatedStoragePath, removeError);
        return false;
    }

    auto fail = [&](const char* message) {
        std::fprintf(stderr, "[ui-test] %s\n", message);
        scene.releaseRenderResources();
        std::error_code removeError;
        std::filesystem::remove_all(isolatedStoragePath, removeError);
        return false;
    };

    // 1. Clean Home screen: full-window #setup (top=0), NO #header, NO System button, Help + Quit at bottom of menu.
    const auto setupBounds = readElementBoundsLogical(desktop, "setup");
    auto* header = desktop.document()->GetElementById("header");
    auto* loadButton = desktop.document()->GetElementById("loadPlanet");
    auto* saveButton = desktop.document()->GetElementById("savePlanet");
    auto* helpButton = desktop.document()->GetElementById("help");
    auto* quitButton = desktop.document()->GetElementById("quit");
    if (header != nullptr || saveButton != nullptr || std::abs(setupBounds.top) > 0.5f ||
        std::abs(setupBounds.height - 360.0f) > 0.5f || desktop.document()->GetElementById("setupSystem") != nullptr ||
        desktop.document()->GetElementById("sandbox") != nullptr ||
        desktop.document()->GetElementById("inspect") != nullptr || !helpButton || !helpButton->IsVisible(true) ||
        !quitButton || !quitButton->IsVisible(true)) {
        return fail("Clean Home screen layout contract violated.");
    }
    const auto loadBounds = readElementBoundsLogical(desktop, "loadPlanet");
    const auto helpBounds = readElementBoundsLogical(desktop, "help");
    const auto quitBounds = readElementBoundsLogical(desktop, "quit");
    if (!(loadBounds.top < helpBounds.top && helpBounds.top < quitBounds.top)) {
        return fail("Expected Help and Quit below Load at bottom of Home menu.");
    }
    if (!loadButton || !loadButton->IsClassSet("inactive")) {
        return fail("Expected #loadPlanet inactive when no saved planet archives exist.");
    }
    const float loadCenterX = loadBounds.left + loadBounds.width * 0.5f;
    const float loadCenterY = loadBounds.top + loadBounds.height * 0.5f;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, loadCenterX, loadCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, loadCenterX, loadCenterY);
    if (desktop.document()->GetElementById("storageNotice")->IsVisible(true)) {
        return fail("Clicking inactive #loadPlanet unexpectedly displayed a notice.");
    }

    // 2. Jittered single-click on #help opens Help; F1 closes it; dragging off button cancels click.
    const float helpBorderX = helpBounds.left + 2.0f;
    const float helpBorderY = helpBounds.top + 2.0f;
    const float helpCenterX = helpBounds.left + helpBounds.width * 0.5f;
    const float helpCenterY = helpBounds.top + helpBounds.height * 0.5f;
    sendMouseMotion(desktop, helpBorderX, helpBorderY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, helpBorderX, helpBorderY);
    sendMouseMotion(desktop, helpCenterX, helpCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, helpCenterX, helpCenterY);
    if (!desktop.helpVisible()) {
        return fail("Jittered border->center single-click failed to open Help from Home.");
    }
    sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1);
    if (desktop.helpVisible()) {
        return fail("F1 did not close Help overlay.");
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, helpCenterX, helpCenterY);
    sendMouseMotion(desktop, 10.0f, 10.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, 10.0f, 10.0f);
    if (desktop.helpVisible()) {
        return fail("Dragging off #help button unexpectedly activated it.");
    }

    // Single-click #customPlanet -> #form opens with Cancel -> Esc returns cleanly to Home.
    const auto customBounds = readElementBoundsLogical(desktop, "customPlanet");
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, customBounds.left + 4.0f,
                    customBounds.top + customBounds.height * 0.5f);
    sendMouseMotion(desktop, customBounds.left + customBounds.width * 0.5f,
                    customBounds.top + customBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, customBounds.left + customBounds.width * 0.5f,
                    customBounds.top + customBounds.height * 0.5f);
    if (!desktop.document()->GetElementById("form")->IsVisible(true) ||
        !desktop.document()->GetElementById("cancel")->IsVisible(true) ||
        desktop.document()->GetElementById("resolution") != nullptr) {
        return fail("Single-click #customPlanet did not open custom setup form cleanly without #resolution selector.");
    }
    sendKeyDown(desktop, SDLK_ESCAPE);
    if (!desktop.document()->GetElementById("home")->IsVisible(true)) {
        return fail("Escape from custom setup did not return to home screen.");
    }

    // Double-click (clicks == 2) over a .single button (#play) must be ignored.
    const auto playBounds = readElementBoundsLogical(desktop, "play");
    const float playCenterX = playBounds.left + playBounds.width * 0.5f;
    const float playCenterY = playBounds.top + playBounds.height * 0.5f;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, playCenterX, playCenterY, 2U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, playCenterX, playCenterY, 2U);
    if (!desktop.setupVisible()) {
        return fail("Expected clicks==2 on .single #play button to be ignored.");
    }

    // 3. Start fast planet and verify ultra-compact orbital UI (slim header, no toolbar spam, single-row timeline).
    engine::planetRun::Configuration fastConfiguration{};
    fastConfiguration.seed = 7U;
    fastConfiguration.surfaceRefinements = 2U;
    fastConfiguration.stepCount = 100U;
    fastConfiguration.targetStep = 0U;
    if (!scene.planet.start(fastConfiguration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }
    const auto orbitalViewportCheck = desktop.planetViewport();
    const auto timelineBounds = readElementBoundsLogical(desktop, "timeline");
    auto* shortcutStrip = desktop.document()->GetElementById("shortcutStrip");
    if (orbitalViewportCheck.y != 0 || timelineBounds.height > 44.0f || shortcutStrip == nullptr ||
        !shortcutStrip->IsVisible(true) || desktop.document()->GetElementById("zoomOut") != nullptr ||
        desktop.document()->GetElementById("zoomIn") != nullptr ||
        desktop.document()->GetElementById("resetView") != nullptr ||
        desktop.document()->GetElementById("toggleProjection") != nullptr ||
        desktop.document()->GetElementById("daylight") != nullptr ||
        desktop.document()->GetElementById("flatMap") != nullptr ||
        desktop.document()->GetElementById("grid") != nullptr) {
        return fail(
            "Full-height orbital viewport, removed toolbar/header controls, or shortcut strip contract failed.");
    }
    const auto shortcutBounds = readElementBoundsLogical(desktop, "shortcutStrip");
    sendMouseMotion(desktop, shortcutBounds.left + shortcutBounds.width * 0.5f,
                    shortcutBounds.top + shortcutBounds.height * 0.5f);
    if (const auto* hoveredShortcut = desktop.context() ? desktop.context()->GetHoverElement() : nullptr;
        hoveredShortcut != nullptr && hoveredShortcut->GetId() == "shortcutStrip") {
        return fail("Bottom-left #shortcutStrip must be non-interactive (pointer-events: none).");
    }

    // I key opens Inspector cleanly with Seed in header, Vector arrows kept, and stripped redundant sections removed.
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    if (!desktop.inspectorVisible() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("I shortcut failed to open Inspector.");
    }
    const std::string inspectorSeedText = desktop.document()->GetElementById("inspectorSeed")->GetInnerRML();
    if (inspectorSeedText.find("Seed 7") == std::string::npos ||
        inspectorSeedText.find("Voronoi") != std::string::npos ||
        desktop.document()->GetElementById("surfaceControls") != nullptr ||
        desktop.document()->GetElementById("depthControls") != nullptr ||
        desktop.document()->GetElementById("technical") != nullptr ||
        desktop.document()->GetElementById("inspectorVectorControls") == nullptr) {
        return fail("Streamlined Inspector seed/controls contract violated.");
    }
    sendKeyDown(desktop, SDLK_I, SDL_KMOD_NONE, SDL_SCANCODE_I);
    if (desktop.inspectorVisible() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Second I shortcut failed to close Inspector.");
    }

    // 4. Orbital globe left-drag & right-drag rotate in natural grab direction AND freely cross the pole (>180 deg).
    const auto viewport = desktop.planetViewport();
    const float density = desktop.displayDensityScale();
    const float centerX = (static_cast<float>(viewport.x) + static_cast<float>(viewport.w) * 0.5f) / density;
    const float centerY = (static_cast<float>(viewport.y) + static_cast<float>(viewport.h) * 0.5f) / density;
    float dragStartX = centerX;
    float dragStartY = centerY;
    // Choose an unobstructed planet-canvas point near viewport center so an overlapping POI/bolide pin button does not
    // intercept the initial pointer press.
    const std::array<std::pair<float, float>, 9> candidateOffsets{{
        {0.0f, 0.0f},
        {42.0f, 0.0f},
        {-42.0f, 0.0f},
        {0.0f, 36.0f},
        {0.0f, -36.0f},
        {48.0f, 36.0f},
        {-48.0f, 36.0f},
        {48.0f, -36.0f},
        {-48.0f, -36.0f},
    }};
    for (const auto& [offsetX, offsetY] : candidateOffsets) {
        const float candidateX = centerX + offsetX;
        const float candidateY = centerY + offsetY;
        sendMouseMotion(desktop, candidateX, candidateY);
        const auto* hovered = desktop.context() ? desktop.context()->GetHoverElement() : nullptr;
        if (hovered == nullptr || hovered->GetTagName() != "button") {
            dragStartX = candidateX;
            dragStartY = candidateY;
            break;
        }
    }
    const auto beforeLeftDrag = scene.planet.view();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, dragStartX, dragStartY);
    sendMouseMotion(desktop, dragStartX + 90.0f, dragStartY + 45.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, dragStartX + 90.0f, dragStartY + 45.0f);
    const auto afterLeftDrag = scene.planet.view();
    if ((afterLeftDrag.longitudeRadians - beforeLeftDrag.longitudeRadians) < 0.05 ||
        (afterLeftDrag.latitudeRadians - beforeLeftDrag.latitudeRadians) < 0.02) {
        return fail("Orbital left-drag did not rotate in natural grab direction.");
    }

    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_RIGHT, dragStartX, dragStartY);
    sendMouseMotion(desktop, dragStartX - 80.0f, dragStartY - 35.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_RIGHT, dragStartX - 80.0f, dragStartY - 35.0f);
    const auto afterRightDrag = scene.planet.view();
    if ((afterLeftDrag.longitudeRadians - afterRightDrag.longitudeRadians) < 0.05 ||
        (afterLeftDrag.latitudeRadians - afterRightDrag.latitudeRadians) < 0.02) {
        return fail("Orbital right-drag did not rotate in natural grab direction.");
    }

    // Drag continuously past the North Pole (>180 deg) so upDirection.y flips cleanly negative without clamping.
    double minimumUpY = 1.0;
    for (int dragStep = 0; dragStep < 3; ++dragStep) {
        sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, dragStartX, dragStartY);
        sendMouseMotion(desktop, dragStartX, dragStartY + 85.0f);
        sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, dragStartX, dragStartY + 85.0f);
        minimumUpY = std::min(
            minimumUpY, engine::camera::computeOrbitalBasis(scene.planet.view().orbitalOrientation).upDirection.y);
    }
    if (!(minimumUpY < -0.85)) {
        return fail("Orbital globe drag failed to rotate freely past the pole.");
    }

    // 5. #navigation gap passes through for orbital drag, R snaps cleanly back to upright Prime Meridian, and
    //    clicking the globe places #inspectionPin which hides on the back hemisphere and deselects when clicked.
    const auto contoursBounds = readElementBoundsLogical(desktop, "toggleContours");
    const auto legendBounds = readElementBoundsLogical(desktop, "toggleLegendPanel");
    const float gapX = 0.5f * (contoursBounds.left + contoursBounds.width + legendBounds.left);
    const float gapY = contoursBounds.top + contoursBounds.height * 0.5f;
    const auto beforeGapDrag = scene.planet.view();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, gapX, gapY);
    sendMouseMotion(desktop, gapX + 60.0f, gapY + 20.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, gapX + 60.0f, gapY + 20.0f);
    if (scene.planet.view().orbitalOrientation == beforeGapDrag.orbitalOrientation) {
        return fail("Drag starting in #navigation gap was blocked.");
    }
    sendKeyDown(desktop, SDLK_R, SDL_KMOD_NONE, SDL_SCANCODE_R);
    const auto resetBasis = engine::camera::computeOrbitalBasis(scene.planet.view().orbitalOrientation);
    if (!(resetBasis.upDirection.y > 0.999 && resetBasis.backDirection.x > 0.999)) {
        return fail("Pressing R did not restore upright Prime Meridian framing.");
    }
    if (!drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed redrawing after R camera reset.");
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY, 1U, 100'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY, 1U, 120'000'000U);
    if (!scene.planet.view().selection.has_value() || !desktop.inspectionPinVisible() ||
        desktop.document()->GetElementById("inspectionPin") == nullptr) {
        return fail("Single-click on globe did not show #inspectionPin at clicked location.");
    }
    // Rotating 180 degrees onto the far hemisphere hides #inspectionPin; rotating back restores it.
    auto backHemisphereView = scene.planet.view();
    backHemisphereView = engine::planetView::setViewSphericalAngles(backHemisphereView, std::numbers::pi, 0.0);
    if (!scene.planet.applyView(backHemisphereView) || !drawTestFrame(graphics, desktop, scene) ||
        desktop.inspectionPinVisible()) {
        return fail("#inspectionPin did not hide when rotated onto the back hemisphere.");
    }
    sendKeyDown(desktop, SDLK_R, SDL_KMOD_NONE, SDL_SCANCODE_R);
    if (!drawTestFrame(graphics, desktop, scene) || !desktop.inspectionPinVisible()) {
        return fail("#inspectionPin did not reappear after rotating back to front hemisphere.");
    }
    const auto pinBounds = readElementBoundsLogical(desktop, "inspectionPin");
    const float pinClickX = pinBounds.left + pinBounds.width * 0.5f;
    const float pinClickY = pinBounds.top + pinBounds.height * 0.5f;
    sendMouseMotion(desktop, pinClickX, pinClickY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, pinClickX, pinClickY, 1U, 600'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, pinClickX, pinClickY, 1U, 620'000'000U);
    if (scene.planet.view().selection.has_value() || desktop.inspectionPinVisible() ||
        desktop.document()->GetElementById("inspectionPin") != nullptr) {
        return fail("Clicking #inspectionPin did not deselect location and hide pin.");
    }

    // Keyboard shortcuts D (daylight) and F1 (Help) work without the removed secondary toolbar.
    const bool daylightBefore = scene.planet.view().daylight;
    if (!daylightBefore) {
        return fail("Expected solar daylight enabled by default in orbital view.");
    }
    sendKeyDown(desktop, SDLK_D);
    if (scene.planet.view().daylight == daylightBefore) {
        return fail("D keyboard shortcut did not toggle daylight.");
    }
    sendKeyDown(desktop, SDLK_D);
    sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1);
    if (!desktop.helpVisible()) {
        return fail("F1 did not open Help overlay in orbital view.");
    }
    sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1);

    // 6. 2:1 cover flat map fills 100% edge-to-edge (scale >= 1), pans 1:1 horizontally & vertically within pole
    // clamps, and zooms cleanly via mouse wheel.
    if (!scene.planet.setFlatMap(true) || !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }
    const auto beforeFlatDrag = scene.planet.view();
    const float flatAspect = static_cast<float>(viewport.w) / static_cast<float>(std::max(1, viewport.h));
    const glm::vec2 baseFlatScale =
        engine::camera::computeOrbitalFlatMapScale(flatAspect, static_cast<float>(beforeFlatDrag.flatZoom));
    const double baseMaximumLatitude = (std::numbers::pi * 0.5) * (1.0 - 1.0 / std::max(baseFlatScale.y, 1.0f));
    if (std::abs(beforeFlatDrag.flatZoom - 1.0) > 1.0e-5 || baseFlatScale.x < 1.0f - 1.0e-5f ||
        baseFlatScale.y < 1.0f - 1.0e-5f ||
        std::abs(beforeFlatDrag.flatCenterLatitudeRadians) > baseMaximumLatitude + 1.0e-5) {
        return fail("Expected edge-to-edge cover flat map (zoom=1.0, scale>=1, clamped latitude).");
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, dragStartX, dragStartY);
    sendMouseMotion(desktop, dragStartX + 70.0f, dragStartY + 30.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, dragStartX + 70.0f, dragStartY + 30.0f);
    const auto afterFlatDrag = scene.planet.view();
    if ((beforeFlatDrag.flatCenterLongitudeRadians - afterFlatDrag.flatCenterLongitudeRadians) < 0.05 ||
        std::abs(afterFlatDrag.flatCenterLatitudeRadians) > baseMaximumLatitude + 1.0e-4) {
        return fail("2:1 flat map drag at zoom 1.0 failed horizontal pan or pole latitude clamp.");
    }
    sendMouseWheel(desktop, dragStartX, dragStartY, 6.0f);
    const auto zoomedFlat = scene.planet.view();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, dragStartX, dragStartY);
    sendMouseMotion(desktop, dragStartX, dragStartY + 40.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, dragStartX, dragStartY + 40.0f);
    const auto pannedZoomedFlat = scene.planet.view();
    if (zoomedFlat.flatZoom <= 1.5 ||
        (pannedZoomedFlat.flatCenterLatitudeRadians - zoomedFlat.flatCenterLatitudeRadians) < 0.05) {
        return fail("2:1 flat map wheel zoom or natural vertical drag failed.");
    }
    if (!drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed redrawing zoomed 2:1 flat map before inspection pin check.");
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, dragStartX, dragStartY, 1U, 1'000'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, dragStartX, dragStartY, 1U, 1'020'000'000U);
    if (!scene.planet.view().selection.has_value() || !desktop.inspectionPinVisible() ||
        desktop.document()->GetElementById("inspectionPin") == nullptr) {
        return fail("Single-click on 2:1 flat map did not place #inspectionPin.");
    }
    const auto flatPinBounds = readElementBoundsLogical(desktop, "inspectionPin");
    const float flatPinClickX = flatPinBounds.left + flatPinBounds.width * 0.5f;
    const float flatPinClickY = flatPinBounds.top + flatPinBounds.height * 0.5f;
    sendMouseMotion(desktop, flatPinClickX, flatPinClickY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, flatPinClickX, flatPinClickY, 1U,
                    1'600'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, flatPinClickX, flatPinClickY, 1U,
                    1'620'000'000U);
    if (scene.planet.view().selection.has_value() || desktop.inspectionPinVisible() ||
        desktop.document()->GetElementById("inspectionPin") != nullptr) {
        return fail("Clicking #inspectionPin on 2:1 flat map did not deselect and hide pin.");
    }

    scene.releaseRenderResources();
    std::error_code removeError;
    std::filesystem::remove_all(isolatedStoragePath, removeError);
    return true;
}

} // namespace

bool verifyDesktopUiInteractions(render::device::GraphicsDevice& graphicsDevice) {
    const bool clickAndDrag = checkSingleClickAndDrag(graphicsDevice);
    const bool statesAndNotices = verifyDisabledStatesAndNotices(graphicsDevice);
    const bool surfaceAndMap = verifySurfaceControlsAndMapInteractions(graphicsDevice);
    const bool timelineLocked = verifyTimelineLayoutInvariance(graphicsDevice);
    const bool mapPointsOfInterestAndOverlays = verifyMapPointOfInterestAndOverlayControls(graphicsDevice);
    const bool archetypeMapPanelAndPins = verifyArchetypeMapPanelAndSmartPins(graphicsDevice);
    const bool planetaryClockAndMeridian = verifyPlanetaryClockHudAndPrimeMeridian(graphicsDevice);
    const bool performanceOverlay = verifyPerformanceOverlayAndTelemetry(graphicsDevice);
    const bool fastGenerationDecoupling = verifyFastGenerationDecoupling();
    std::printf("Single-click jitter & orbital drag %d, disabled states & notices %d, surface controls & 2:1 map %d, "
                "non-jumping timeline %d, map POI & overlays %d, archetypes map & pins %d, clock HUD & meridian %d, "
                "F3 performance overlay %d, fast decoupling %d\n",
                clickAndDrag, statesAndNotices, surfaceAndMap, timelineLocked, mapPointsOfInterestAndOverlays,
                archetypeMapPanelAndPins, planetaryClockAndMeridian, performanceOverlay, fastGenerationDecoupling);
    return clickAndDrag && statesAndNotices && surfaceAndMap && timelineLocked && mapPointsOfInterestAndOverlays &&
           archetypeMapPanelAndPins && planetaryClockAndMeridian && performanceOverlay && fastGenerationDecoupling;
}

} // namespace derivean::application::test
