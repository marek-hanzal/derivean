// Cohesive SDL desktop resize fixtures for ordered events, picking, dragging, and stationary inspection (423 lines).
#include "DesktopMapResizeTests.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "planet/inspection/fn/SamplePlanetCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>

namespace derivean::application::test {
namespace {

constexpr int originalWindowSize = 800;
constexpr int resizedWindowWidth = 1000;
constexpr int resizedWindowHeight = 800;
constexpr float pointerX = 600.0f;
constexpr float dragEast = 60.0f;
constexpr float dragDown = 30.0f;

struct ResizeCase {
    const char* name;
    int pixelWidth;
    int pixelHeight;
    float pointerY;
};

SDL_Event windowSizeEvent(SDL_EventType type, SDL_WindowID windowId, int width, int height) {
    SDL_Event event{};
    event.window.type = type;
    event.window.windowID = windowId;
    event.window.data1 = width;
    event.window.data2 = height;
    return event;
}

SDL_Event leftButtonEvent(SDL_EventType type, SDL_WindowID windowId, float x, float y) {
    SDL_Event event{};
    event.button.type = type;
    event.button.windowID = windowId;
    event.button.button = SDL_BUTTON_LEFT;
    event.button.x = x;
    event.button.y = y;
    return event;
}

SDL_Event leftButtonMotion(SDL_WindowID windowId, float x, float y) {
    SDL_Event event{};
    event.motion.type = SDL_EVENT_MOUSE_MOTION;
    event.motion.windowID = windowId;
    event.motion.state = SDL_BUTTON_LMASK;
    event.motion.x = x;
    event.motion.y = y;
    event.motion.xrel = dragEast;
    event.motion.yrel = dragDown;
    return event;
}

bool verifyResizeCase(SDL_Window* window, const ResizeCase& resize, bool drag) {
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    auto& camera = world.cameraState;
    camera.orbitalFlatMapEnabled = true;
    camera.orbitalFlatCenterLonRadians = 0.0f;
    camera.orbitalFlatCenterLatRadians = 0.0f;
    camera.orbitalFlatZoom = drag ? 2.0f : 1.0f;
    input::DesktopInputState inputState{};
    input::DesktopViewport viewport{originalWindowSize, originalWindowSize, originalWindowSize, originalWindowSize};
    ui::DiagnosticHud diagnosticOverlay;
    const auto windowId = SDL_GetWindowID(window);
    const auto dispatch = [&](const SDL_Event& event) {
        input::handleDesktopEvent(event, window, diagnosticOverlay, world, inputState, viewport, 0.0);
    };

    // Put the exact event ordering through the production router without waiting for a second main-loop iteration.
    if (drag) {
        dispatch(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_DOWN, windowId, pointerX - dragEast, resize.pointerY - dragDown));
    }
    dispatch(windowSizeEvent(SDL_EVENT_WINDOW_RESIZED, windowId, resizedWindowWidth, resizedWindowHeight));
    dispatch(windowSizeEvent(SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED, windowId, resizedWindowWidth, resizedWindowHeight));
    if (resize.pixelWidth != resizedWindowWidth || resize.pixelHeight != resizedWindowHeight) {
        dispatch(windowSizeEvent(SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED, windowId, resize.pixelWidth, resize.pixelHeight));
        dispatch(windowSizeEvent(SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED, windowId, 0, 0));
    }
    if (drag) {
        dispatch(leftButtonMotion(windowId, pointerX, resize.pointerY));
    } else {
        dispatch(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_DOWN, windowId, pointerX, resize.pointerY));
    }
    dispatch(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_UP, windowId, pointerX, resize.pointerY));

    constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
    constexpr double coordinateToleranceDegrees = 0.0002;
    const double drawableAspect = static_cast<double>(resize.pixelWidth) / resize.pixelHeight;
    // These fixtures are inside the uncapped portion of the equirectangular viewport.
    const double horizontalScale = 0.92 * camera.orbitalFlatZoom;
    const double verticalScale = 0.46 * drawableAspect * camera.orbitalFlatZoom;
    if (drag) {
        const double expectedLongitude = -360.0 * dragEast / (resizedWindowWidth * horizontalScale);
        const double expectedLatitude = 180.0 * dragDown / (resizedWindowHeight * verticalScale);
        const double longitude = camera.orbitalFlatCenterLonRadians * degreesPerRadian;
        const double latitude = camera.orbitalFlatCenterLatRadians * degreesPerRadian;
        const auto normalizedPointer = input::computeNormalizedDesktopPointerPosition(inputState, viewport);
        const bool passed = !world.pendingSurfaceTransition.pendingRegionSwitch && !inputState.globeLeftMouseDragging &&
            std::abs(normalizedPointer.x - pointerX / resizedWindowWidth) < 1.0e-6f &&
            std::abs(normalizedPointer.y - resize.pointerY / resizedWindowHeight) < 1.0e-6f &&
            std::abs(longitude - expectedLongitude) < coordinateToleranceDegrees &&
            std::abs(latitude - expectedLatitude) < coordinateToleranceDegrees;
        std::printf(
            "[test-gpu] #313 %s drag: longitude %.5f/%.5f latitude %.5f/%.5f (%s)\n",
            resize.name, longitude, expectedLongitude, latitude, expectedLatitude, passed ? "PASS" : "FAIL"
        );
        return passed;
    }

    const double expectedLongitude = (2.0 * pointerX / resizedWindowWidth - 1.0) * 180.0 / horizontalScale;
    const double expectedLatitude = (1.0 - 2.0 * resize.pointerY / resizedWindowHeight) * 90.0 / verticalScale;
    const auto target = simulation::sphere::computeGeographicCoordinatesDegrees(
        world.pendingSurfaceTransition.targetAnchor.anchorDirection
    );
    const bool passed = world.pendingSurfaceTransition.pendingRegionSwitch &&
        std::abs(target.longitudeDegrees - expectedLongitude) < coordinateToleranceDegrees &&
        std::abs(target.latitudeDegrees - expectedLatitude) < coordinateToleranceDegrees;
    std::printf(
        "[test-gpu] #313 %s click: longitude %.5f/%.5f latitude %.5f/%.5f (%s)\n",
        resize.name, target.longitudeDegrees, expectedLongitude, target.latitudeDegrees, expectedLatitude,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyQueuedResizeCase(bool drag) {
    constexpr int finalWindowWidth = 1200;
    constexpr float pointerY = 400.0f;

    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> window{
        SDL_CreateWindow("Desktop resize event order", originalWindowSize, originalWindowSize,
                         SDL_WINDOW_HIDDEN | SDL_WINDOW_RESIZABLE),
        SDL_DestroyWindow,
    };
    if (!window) {
        return false;
    }
    SDL_PumpEvents();
    auto viewport = input::readDesktopViewport(window.get());
    input::DesktopEventQueue events;
    if (!viewport || !events.initialize(window.get())) {
        return false;
    }
    SDL_Event event{};
    while (events.poll(event)) {
    }

    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    auto& camera = world.cameraState;
    camera.orbitalFlatMapEnabled = true;
    camera.orbitalFlatCenterLonRadians = 0.0f;
    camera.orbitalFlatCenterLatRadians = 0.0f;
    camera.orbitalFlatZoom = drag ? 2.0f : 1.0f;
    input::DesktopInputState inputState{};
    ui::DiagnosticHud diagnosticOverlay;

    const auto resizeWindow = [&](int width) {
        return SDL_SetWindowSize(window.get(), width, resizedWindowHeight) && SDL_SyncWindow(window.get());
    };
    const auto push = [](SDL_Event queuedEvent) { return SDL_PushEvent(&queuedEvent); };
    const auto windowIdentifier = SDL_GetWindowID(window.get());
    if (!resizeWindow(resizedWindowWidth)) {
        return false;
    }
    const auto intermediate = input::readDesktopViewport(window.get());
    if (!intermediate || intermediate->windowWidth != resizedWindowWidth) {
        return false;
    }

    // SDL_SyncWindow updates the real window without draining the event queue.
    // The second native resize supersedes the first if the queue does not preserve it.
    if (!push(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_DOWN, windowIdentifier,
                              drag ? pointerX - dragEast : pointerX, drag ? pointerY - dragDown : pointerY)) ||
        (drag && !push(leftButtonMotion(windowIdentifier, pointerX, pointerY))) ||
        !push(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_UP, windowIdentifier, pointerX, pointerY)) ||
        !resizeWindow(finalWindowWidth)) {
        return false;
    }

    while (events.poll(event)) {
        input::handleDesktopEvent(event, window.get(), diagnosticOverlay, world, inputState, *viewport, 0.0);
    }

    constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
    constexpr double coordinateToleranceDegrees = 0.0002;
    const double drawableAspect = static_cast<double>(intermediate->pixelWidth) / intermediate->pixelHeight;
    const double horizontalScale = 0.92 * camera.orbitalFlatZoom;
    const double verticalScale = 0.46 * drawableAspect * camera.orbitalFlatZoom;
    const auto target = simulation::sphere::computeGeographicCoordinatesDegrees(
        world.pendingSurfaceTransition.targetAnchor.anchorDirection
    );
    const double longitude = drag ? camera.orbitalFlatCenterLonRadians * degreesPerRadian : target.longitudeDegrees;
    const double latitude = drag ? camera.orbitalFlatCenterLatRadians * degreesPerRadian : target.latitudeDegrees;
    const double expectedLongitude = drag
        ? -360.0 * dragEast / (resizedWindowWidth * horizontalScale)
        : (2.0 * pointerX / resizedWindowWidth - 1.0) * 180.0 / horizontalScale;
    const double expectedLatitude = drag ? 180.0 * dragDown / (resizedWindowHeight * verticalScale) : 0.0;
    const bool passed = viewport->windowWidth == finalWindowWidth && !inputState.globeLeftMouseDragging &&
        world.pendingSurfaceTransition.pendingRegionSwitch != drag &&
        std::abs(longitude - expectedLongitude) < coordinateToleranceDegrees &&
        std::abs(latitude - expectedLatitude) < coordinateToleranceDegrees;
    std::printf(
        "[test-gpu] #313 native resize queue %s: longitude %.5f/%.5f latitude %.5f/%.5f final width %d (%s)\n",
        drag ? "drag" : "click", longitude, expectedLongitude, latitude, expectedLatitude,
        viewport->windowWidth, passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyStationaryInspectorAfterResize(
    SDL_Window* window,
    const char* description,
    const input::DesktopViewport& resizedViewport
) {
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    world.cameraState.orbitalFlatMapEnabled = true;
    world.cameraState.orbitalFlatCenterLonRadians = 0.0f;
    world.cameraState.orbitalFlatCenterLatRadians = 0.0f;
    world.cameraState.orbitalFlatZoom = 1.0f;
    input::DesktopInputState inputState{};
    input::DesktopViewport viewport{originalWindowSize, originalWindowSize, originalWindowSize, originalWindowSize};
    ui::DiagnosticHud diagnosticOverlay;
    const auto windowId = SDL_GetWindowID(window);
    const auto dispatch = [&](const SDL_Event& event) {
        input::handleDesktopEvent(event, window, diagnosticOverlay, world, inputState, viewport, 0.0);
    };

    constexpr float pointerY = 400.0f;
    SDL_Event motion{};
    motion.motion.type = SDL_EVENT_MOUSE_MOTION;
    motion.motion.windowID = windowId;
    motion.motion.x = pointerX;
    motion.motion.y = pointerY;
    dispatch(motion);
    dispatch(windowSizeEvent(SDL_EVENT_WINDOW_RESIZED, windowId, resizedViewport.windowWidth, resizedViewport.windowHeight));
    dispatch(windowSizeEvent(
        SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED, windowId,
        static_cast<int>(resizedViewport.pixelWidth), static_cast<int>(resizedViewport.pixelHeight)
    ));
    if (resizedViewport.pixelWidth != static_cast<std::uint32_t>(resizedViewport.windowWidth)) {
        dispatch(windowSizeEvent(SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED, windowId, 0, 0));
    }

    const auto normalizedPointer = input::computeNormalizedDesktopPointerPosition(inputState, viewport);
    const auto report = engine::world::buildFrameDiagnosticReport(
        world, {}, input::computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight),
        normalizedPointer.x, normalizedPointer.y, 60.0
    );
    dispatch(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_DOWN, windowId, pointerX, pointerY));
    dispatch(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_UP, windowId, pointerX, pointerY));
    const auto target = simulation::planet::samplePlanetAtDirection(
        world.planetGrid, world.planetConfiguration, world.currentPlanetState,
        world.pendingSurfaceTransition.targetAnchor.anchorDirection
    );
    const bool passed = report.hasInspectedPlanetCell && world.pendingSurfaceTransition.pendingRegionSwitch &&
        report.inspectedPlanetCell.cellIndex == target.cellIndex;
    std::printf(
        "[test-gpu] #350 %s: inspector %.2f / %.2f (cell %u), click %.2f / %.2f (cell %u) (%s)\n",
        description, report.inspectedPlanetCell.longitudeDegrees, report.inspectedPlanetCell.latitudeDegrees,
        report.inspectedPlanetCell.cellIndex, target.longitudeDegrees, target.latitudeDegrees, target.cellIndex,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyFlatMapInspectorOutsideViewport(SDL_Window* window) {
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    auto& camera = world.cameraState;
    camera.orbitalFlatMapEnabled = true;
    camera.orbitalFlatCenterLonRadians = 0.0f;
    camera.orbitalFlatCenterLatRadians = 0.0f;
    camera.orbitalFlatZoom = 2.0f;
    input::DesktopInputState inputState{};
    input::DesktopViewport viewport{originalWindowSize, originalWindowSize, originalWindowSize, originalWindowSize};
    ui::DiagnosticHud diagnosticOverlay;
    const auto windowId = SDL_GetWindowID(window);
    const auto dispatch = [&](const SDL_Event& event) {
        input::handleDesktopEvent(event, window, diagnosticOverlay, world, inputState, viewport, 0.0);
    };
    const auto resize = [&](int width, int height) {
        dispatch(windowSizeEvent(SDL_EVENT_WINDOW_RESIZED, windowId, width, height));
        dispatch(windowSizeEvent(SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED, windowId, width, height));
    };
    const auto inspect = [&](const glm::vec2& normalizedPointer) {
        return engine::world::buildFrameDiagnosticReport(
            world, {}, input::computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight),
            normalizedPointer.x, normalizedPointer.y, 60.0
        ).hasInspectedPlanetCell;
    };

    SDL_Event motion{};
    motion.motion.type = SDL_EVENT_MOUSE_MOTION;
    motion.motion.windowID = windowId;
    motion.motion.x = pointerX;
    motion.motion.y = 400.0f;
    dispatch(motion);
    const bool inspectedBeforeShrink = inspect(input::computeNormalizedDesktopPointerPosition(inputState, viewport));
    resize(500, originalWindowSize);
    const auto pointerAfterShrink = input::computeNormalizedDesktopPointerPosition(inputState, viewport);
    const bool inspectedAfterShrink = inspect(pointerAfterShrink);
    const bool shrinkPassed = inspectedBeforeShrink && pointerAfterShrink == glm::vec2{1.2f, 0.5f} &&
        !inspectedAfterShrink;

    camera.orbitalFlatZoom = 5.0f;
    resize(1440, 900);
    const bool inspectedBeforeLeave = inspect(input::computeNormalizedDesktopPointerPosition(inputState, viewport));
    dispatch(windowSizeEvent(SDL_EVENT_WINDOW_MOUSE_LEAVE, windowId, 0, 0));
    const auto pointerAfterLeave = input::computeNormalizedDesktopPointerPosition(inputState, viewport);
    const bool inspectedAfterLeave = inspect(pointerAfterLeave);
    const bool leavePassed = inspectedBeforeLeave && pointerAfterLeave == glm::vec2{-1.0f, -1.0f} &&
        !inspectedAfterLeave;

    std::printf(
        "[test-gpu] #359 flat map: window shrink hit=%d -> %d (%s), mouse leave hit=%d -> %d (%s)\n",
        inspectedBeforeShrink, inspectedAfterShrink, shrinkPassed ? "PASS" : "FAIL",
        inspectedBeforeLeave, inspectedAfterLeave, leavePassed ? "PASS" : "FAIL"
    );
    return shrinkPassed && leavePassed;
}

bool verifyOrbitalLandingAcrossResize(SDL_Window* window) {
    constexpr float pointerY = 400.0f;
    struct OrbitalResizeCase {
        const char* description;
        SDL_EventType eventType;
        int eventWidth;
        int eventHeight;
        bool invalidates = true;
        bool foreignWindow = false;
    };
    constexpr std::array cases{
        OrbitalResizeCase{"window resize", SDL_EVENT_WINDOW_RESIZED, resizedWindowWidth, resizedWindowHeight},
        OrbitalResizeCase{"drawable resize", SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED, 1501, 1199},
        OrbitalResizeCase{"display scale", SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED, 0, 0},
        OrbitalResizeCase{"duplicate size", SDL_EVENT_WINDOW_RESIZED, originalWindowSize, originalWindowSize, false},
        OrbitalResizeCase{"empty drawable", SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED, 0, 0, false},
        OrbitalResizeCase{"another window", SDL_EVENT_WINDOW_RESIZED, resizedWindowWidth, resizedWindowHeight, false, true},
    };
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    world.cameraState.orbitalFlatMapEnabled = false;
    ui::DiagnosticHud diagnosticOverlay;
    const auto windowIdentifier = SDL_GetWindowID(window);
    bool passed = true;
    for (const auto& testCase : cases) {
        input::DesktopInputState inputState{};
        input::DesktopViewport viewport{originalWindowSize, originalWindowSize, originalWindowSize, originalWindowSize};
        const auto dispatch = [&](const SDL_Event& event) {
            input::handleDesktopEvent(event, window, diagnosticOverlay, world, inputState, viewport, 0.0);
        };
        const auto click = [&] {
            dispatch(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_DOWN, windowIdentifier, pointerX, pointerY));
            dispatch(leftButtonEvent(SDL_EVENT_MOUSE_BUTTON_UP, windowIdentifier, pointerX, pointerY));
        };

        click();
        const glm::vec2 originalPointer{0.75f, 0.5f};
        const bool queuedBeforeResize = inputState.orbitalLandingPointer == originalPointer;
        const auto previousGeneration = inputState.orbitalPointerGeneration;
        dispatch(windowSizeEvent(testCase.eventType, windowIdentifier + testCase.foreignWindow,
                                 testCase.eventWidth, testCase.eventHeight));
        const bool correctInvalidation = testCase.invalidates
            ? !inputState.orbitalLandingPointer && inputState.orbitalPointerGeneration != previousGeneration
            : inputState.orbitalLandingPointer == originalPointer && inputState.orbitalPointerGeneration == previousGeneration;
        const auto resizeGeneration = inputState.orbitalPointerGeneration;
        click();
        const glm::vec2 expectedPointer = testCase.invalidates && testCase.eventType == SDL_EVENT_WINDOW_RESIZED
            ? glm::vec2{0.6f, 0.5f}
            : originalPointer;
        const bool queuedAfterResize = inputState.orbitalLandingPointer == expectedPointer &&
            inputState.orbitalPointerGeneration == resizeGeneration &&
            !world.pendingSurfaceTransition.pendingRegionSwitch;
        const bool casePassed = queuedBeforeResize && correctInvalidation && queuedAfterResize;
        std::printf("[test-gpu] #360 %s: before=%d invalidation=%d after=%d (%s)\n",
                    testCase.description, queuedBeforeResize, correctInvalidation, queuedAfterResize,
                    casePassed ? "PASS" : "FAIL");
        passed &= casePassed;
    }
    return passed;
}

} // namespace

bool verifyDesktopMapResize(SDL_Window* window) {
    constexpr std::array resizeCases{
        ResizeCase{"resized", resizedWindowWidth, resizedWindowHeight, 400.0f},
        ResizeCase{"density changed", 1501, 1199, 510.0f},
    };
    bool passed = true;
    for (const auto& resize : resizeCases) {
        passed &= verifyResizeCase(window, resize, false);
        passed &= verifyResizeCase(window, resize, true);
    }
    passed &= verifyQueuedResizeCase(false);
    passed &= verifyQueuedResizeCase(true);
    passed &= verifyOrbitalLandingAcrossResize(window);
    passed &= verifyStationaryInspectorAfterResize(window, "width only", {1000, 800, 1000U, 800U});
    passed &= verifyStationaryInspectorAfterResize(window, "height only", {800, 1000, 800U, 1000U});
    passed &= verifyStationaryInspectorAfterResize(window, "backing scale changed", {1000, 1000, 1501U, 1499U});
    passed &= verifyFlatMapInspectorOutsideViewport(window);
    return passed;
}

} // namespace derivean::application::test
