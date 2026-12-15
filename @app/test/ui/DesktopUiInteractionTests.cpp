#include "GpuContractTests.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

bool checkSingleClickAndDrag(render::device::GraphicsDevice& graphics) {
    TemporaryStorageDirectory storage;
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 640, 360, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    scene.planet.prepareStorage(storage.directories);
    desktop.bindPlanet(scene.planet);
    if (!drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }

    // 1. Fresh directory: #loadPlanet and #savePlanet start inactive; clicking #loadPlanet must do nothing.
    auto* loadButton = desktop.document()->GetElementById("loadPlanet");
    auto* saveButton = desktop.document()->GetElementById("savePlanet");
    if (!loadButton || !saveButton || !loadButton->IsClassSet("inactive") || !saveButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #loadPlanet and #savePlanet inactive before planet/save.\n");
        scene.releaseRenderResources();
        return false;
    }
    const auto loadBounds = readElementBoundsLogical(desktop, "loadPlanet");
    const float loadCenterX = loadBounds.left + loadBounds.width * 0.5f;
    const float loadCenterY = loadBounds.top + loadBounds.height * 0.5f;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, loadCenterX, loadCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, loadCenterX, loadCenterY);
    if (desktop.document()->GetElementById("storageNotice")->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Clicking inactive #loadPlanet unexpectedly displayed a notice.\n");
        scene.releaseRenderResources();
        return false;
    }

    // 2. Jittered single-click from button border (padding) to button center must activate once.
    const auto inspectBounds = readElementBoundsLogical(desktop, "inspect");
    const float borderX = inspectBounds.left + 2.0f;
    const float borderY = inspectBounds.top + 2.0f;
    const float centerX = inspectBounds.left + inspectBounds.width * 0.5f;
    const float centerY = inspectBounds.top + inspectBounds.height * 0.5f;
    sendMouseMotion(desktop, borderX, borderY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, borderX, borderY);
    sendMouseMotion(desktop, centerX, centerY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY);
    if (!desktop.inspectorVisible()) {
        std::fprintf(stderr, "[ui-test] Jittered border->center single-click failed to open inspector.\n");
        scene.releaseRenderResources();
        return false;
    }
    // Stationary click closes inspector once (no double-fire).
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY);
    if (desktop.inspectorVisible()) {
        std::fprintf(stderr, "[ui-test] Stationary single-click double-fired or failed to close inspector.\n");
        scene.releaseRenderResources();
        return false;
    }
    // Pressing on button then releasing outside cancels the click.
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY);
    sendMouseMotion(desktop, 10.0f, 10.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, 10.0f, 10.0f);
    if (desktop.inspectorVisible()) {
        std::fprintf(stderr, "[ui-test] Dragging off button unexpectedly activated it.\n");
        scene.releaseRenderResources();
        return false;
    }

    // Single-click #customPlanet -> #cancel verifies immediate context_->Update() layout transitions.
    const auto customBounds = readElementBoundsLogical(desktop, "customPlanet");
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, customBounds.left + 4.0f,
                    customBounds.top + customBounds.height * 0.5f);
    sendMouseMotion(desktop, customBounds.left + customBounds.width * 0.5f,
                    customBounds.top + customBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, customBounds.left + customBounds.width * 0.5f,
                    customBounds.top + customBounds.height * 0.5f);
    if (!desktop.document()->GetElementById("form")->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Single-click #customPlanet did not open custom setup form.\n");
        scene.releaseRenderResources();
        return false;
    }
    sendKeyDown(desktop, SDLK_ESCAPE);
    if (!desktop.document()->GetElementById("home")->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Escape from custom setup did not return to home screen.\n");
        scene.releaseRenderResources();
        return false;
    }

    // Double-click (clicks == 2) over #text inside a .single button (#play) must be ignored.
    const auto playBounds = readElementBoundsLogical(desktop, "play");
    const float playCenterX = playBounds.left + playBounds.width * 0.5f;
    const float playCenterY = playBounds.top + playBounds.height * 0.5f;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, playCenterX, playCenterY, 2U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, playCenterX, playCenterY, 2U);
    if (!desktop.setupVisible()) {
        std::fprintf(stderr, "[ui-test] Expected clicks==2 on .single #play button to be ignored.\n");
        scene.releaseRenderResources();
        return false;
    }

    // 3. Start fast planet and render orbital globe frame.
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

    // 4. Orbital globe left-drag AND right-drag rotate camera in natural grab-and-drag direction.
    const auto viewport = desktop.planetViewport();
    const float density = desktop.displayDensityScale();
    const float dragStartX = (static_cast<float>(viewport.x) + static_cast<float>(viewport.w) * 0.5f) / density;
    const float dragStartY = (static_cast<float>(viewport.y) + static_cast<float>(viewport.h) * 0.5f) / density;
    const auto beforeLeftDrag = scene.planet.view();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, dragStartX, dragStartY);
    sendMouseMotion(desktop, dragStartX + 90.0f, dragStartY + 45.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, dragStartX + 90.0f, dragStartY + 45.0f);
    const auto afterLeftDrag = scene.planet.view();
    if ((afterLeftDrag.longitudeRadians - beforeLeftDrag.longitudeRadians) < 0.05 ||
        (afterLeftDrag.latitudeRadians - beforeLeftDrag.latitudeRadians) < 0.02) {
        std::fprintf(stderr, "[ui-test] Orbital left-drag did not rotate in natural grab direction.\n");
        scene.releaseRenderResources();
        return false;
    }

    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_RIGHT, dragStartX, dragStartY);
    sendMouseMotion(desktop, dragStartX - 80.0f, dragStartY - 35.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_RIGHT, dragStartX - 80.0f, dragStartY - 35.0f);
    const auto afterRightDrag = scene.planet.view();
    if ((afterLeftDrag.longitudeRadians - afterRightDrag.longitudeRadians) < 0.05 ||
        (afterLeftDrag.latitudeRadians - afterRightDrag.latitudeRadians) < 0.02) {
        std::fprintf(stderr, "[ui-test] Orbital right-drag did not rotate in natural grab direction.\n");
        scene.releaseRenderResources();
        return false;
    }

    // 5. #navigation gap passes through for orbital drag while #daylight button toggles on jittered single-click.
    const auto resetBounds = readElementBoundsLogical(desktop, "resetView");
    const auto daylightBounds = readElementBoundsLogical(desktop, "daylight");
    const float gapX = 0.5f * (resetBounds.left + resetBounds.width + daylightBounds.left);
    const float gapY = resetBounds.top + resetBounds.height * 0.5f;
    const auto beforeGapDrag = scene.planet.view();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, gapX, gapY);
    sendMouseMotion(desktop, gapX + 60.0f, gapY + 20.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, gapX + 60.0f, gapY + 20.0f);
    if (std::abs(scene.planet.view().longitudeRadians - beforeGapDrag.longitudeRadians) < 0.03) {
        std::fprintf(stderr, "[ui-test] Drag starting in #navigation gap was blocked.\n");
        scene.releaseRenderResources();
        return false;
    }
    const bool daylightBefore = scene.planet.view().daylight;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, daylightBounds.left + 2.0f,
                    daylightBounds.top + daylightBounds.height * 0.5f);
    sendMouseMotion(desktop, daylightBounds.left + daylightBounds.width * 0.5f,
                    daylightBounds.top + daylightBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT,
                    daylightBounds.left + daylightBounds.width * 0.5f,
                    daylightBounds.top + daylightBounds.height * 0.5f);
    if (scene.planet.view().daylight == daylightBefore) {
        std::fprintf(stderr, "[ui-test] #navigation button single-click did not toggle daylight.\n");
        scene.releaseRenderResources();
        return false;
    }

    // 6. 2:1 flat map centers cleanly at zoom 1.0 (zero vertical drift), pans 1:1 horizontally, and pans vertically
    // within pole clamps once zoomed in via mouse wheel.
    if (!scene.planet.setFlatMap(true) || !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }
    const auto beforeFlatDrag = scene.planet.view();
    if (std::abs(beforeFlatDrag.flatZoom - 1.0) > 1.0e-5 ||
        std::abs(beforeFlatDrag.flatCenterLatitudeRadians) > 1.0e-5) {
        std::fprintf(stderr, "[ui-test] Expected centered flat map (zoom=1.0, centerLat=0).\n");
        scene.releaseRenderResources();
        return false;
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, dragStartX, dragStartY);
    sendMouseMotion(desktop, dragStartX + 70.0f, dragStartY + 30.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, dragStartX + 70.0f, dragStartY + 30.0f);
    const auto afterFlatDrag = scene.planet.view();
    if ((beforeFlatDrag.flatCenterLongitudeRadians - afterFlatDrag.flatCenterLongitudeRadians) < 0.05 ||
        std::abs(afterFlatDrag.flatCenterLatitudeRadians) > 1.0e-5) {
        std::fprintf(stderr, "[ui-test] 2:1 flat map drag at zoom 1.0 failed horizontal pan or latitude clamp.\n");
        scene.releaseRenderResources();
        return false;
    }
    sendMouseWheel(desktop, dragStartX, dragStartY, 6.0f);
    const auto zoomedFlat = scene.planet.view();
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, dragStartX, dragStartY);
    sendMouseMotion(desktop, dragStartX, dragStartY + 40.0f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, dragStartX, dragStartY + 40.0f);
    const auto pannedZoomedFlat = scene.planet.view();
    if (zoomedFlat.flatZoom <= 1.5 ||
        (pannedZoomedFlat.flatCenterLatitudeRadians - zoomedFlat.flatCenterLatitudeRadians) < 0.05) {
        std::fprintf(stderr, "[ui-test] 2:1 flat map wheel zoom or natural vertical drag failed.\n");
        scene.releaseRenderResources();
        return false;
    }

    scene.releaseRenderResources();
    return true;
}

} // namespace

bool verifyDesktopUiInteractions(render::device::GraphicsDevice& graphicsDevice) {
    const bool clickAndDrag = checkSingleClickAndDrag(graphicsDevice);
    const bool statesAndNotices = verifyDisabledStatesAndNotices(graphicsDevice);
    const bool surfaceAndMap = verifySurfaceControlsAndMapInteractions(graphicsDevice);
    std::printf("Single-click jitter & orbital drag %d, disabled states & notices %d, surface controls & 2:1 map %d\n",
                clickAndDrag, statesAndNotices, surfaceAndMap);
    return clickAndDrag && statesAndNotices && surfaceAndMap;
}

} // namespace derivean::application::test
