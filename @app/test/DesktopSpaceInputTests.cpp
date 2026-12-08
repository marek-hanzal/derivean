#include "DesktopSpaceInputTests.hpp"

#include "input/surface/fn/ApplySurfaceKeyboardMovement.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include <cstdio>

namespace derivean::application::test {

bool verifyDesktopSpaceInput(SDL_Window* window) {
    using engine::camera::ViewMode;
    engine::world::SimulationWorldState world{};
    ui::DiagnosticHud diagnosticHud;
    input::DesktopInputState desktopInput{};
    input::DesktopViewport viewport{640, 360, 640U, 360U};

    const auto startOnSurface = [&](bool walking) {
        world = engine::world::SimulationWorldState{};
        world.activeViewMode = ViewMode::SurfaceVoxels;
        world.cameraState.isWalkModeEnabled = walking;
        desktopInput = input::DesktopInputState{};
    };
    const auto sendEvent = [&](const SDL_Event& event, double timestampSeconds) {
        input::handleDesktopEvent(event, window, diagnosticHud, world, desktopInput, viewport, timestampSeconds);
    };
    const auto press = [&](SDL_Keycode key, double timestampSeconds, bool repeat = false) {
        SDL_Event event{};
        event.key.type = SDL_EVENT_KEY_DOWN;
        event.key.key = key;
        event.key.repeat = repeat;
        sendEvent(event, timestampSeconds);
    };

    bool passed = true;
    const auto expect = [&](const char* description, ViewMode viewMode, bool walking, bool jumpQueued) {
        const bool matches = world.activeViewMode == viewMode &&
            world.cameraState.isWalkModeEnabled == walking && desktopInput.jumpQueued == jumpQueued;
        if (!matches) {
            std::fprintf(stderr, "[test-gpu] #326 %s: surface=%d walking=%d jump=%d\n",
                description, world.activeViewMode == ViewMode::SurfaceVoxels,
                world.cameraState.isWalkModeEnabled, desktopInput.jumpQueued);
        }
        passed &= matches;
    };

    startOnSurface(true);
    press(SDLK_SPACE, 1.00);
    expect("single Space queues a jump", ViewMode::SurfaceVoxels, true, true);
    press(SDLK_F, 1.08);
    expect("F enters Fly and cancels the queued jump", ViewMode::SurfaceVoxels, false, false);
    press(SDLK_SPACE, 1.16);
    expect("first Space in Fly keeps Fly active", ViewMode::SurfaceVoxels, false, false);
    press(SDLK_SPACE, 1.24);
    expect("second Space in Fly returns to walking", ViewMode::SurfaceVoxels, true, false);
    press(SDLK_SPACE, 1.32);
    expect("consumed pair cannot toggle on a third Space", ViewMode::SurfaceVoxels, true, true);

    startOnSurface(false);
    press(SDLK_SPACE, 2.00);
    press(SDLK_F, 2.08);
    press(SDLK_SPACE, 2.16);
    expect("first Space after manual return to walking jumps", ViewMode::SurfaceVoxels, true, true);

    startOnSurface(true);
    press(SDLK_SPACE, 3.00);
    press(SDLK_TAB, 3.08);
    expect("Tab enters orbit and cancels the queued jump", ViewMode::OrbitalGlobe, true, false);
    press(SDLK_TAB, 3.16);
    expect("return from orbit has no pending jump", ViewMode::SurfaceVoxels, true, false);
    press(SDLK_SPACE, 3.24);
    expect("first Space after Tab round trip jumps", ViewMode::SurfaceVoxels, true, true);

    startOnSurface(true);
    press(SDLK_SPACE, 4.00);
    press(SDLK_1, 4.00);
    press(SDLK_SPACE, 4.00);
    if (!world.isSimulationPaused) {
        std::fprintf(stderr, "[test-gpu] #326 Space in orbit failed to toggle pause\n");
        passed = false;
    }
    press(SDLK_ESCAPE, 4.00);
    press(SDLK_SPACE, 4.00);
    expect("same-frame warp, Escape and Space keep walking", ViewMode::SurfaceVoxels, true, true);

    startOnSurface(true);
    press(SDLK_SPACE, 5.00);
    SDL_Event focusLost{};
    focusLost.window.type = SDL_EVENT_WINDOW_FOCUS_LOST;
    focusLost.window.windowID = SDL_GetWindowID(window);
    sendEvent(focusLost, 5.08);
    expect("keyboard focus loss cancels the queued jump", ViewMode::SurfaceVoxels, true, false);
    SDL_Event focusGained = focusLost;
    focusGained.window.type = SDL_EVENT_WINDOW_FOCUS_GAINED;
    sendEvent(focusGained, 5.12);
    press(SDLK_SPACE, 5.16);
    expect("first Space after focus loss jumps", ViewMode::SurfaceVoxels, true, true);

    startOnSurface(true);
    press(SDLK_SPACE, 6.00);
    press(SDLK_SPACE, 6.08, true);
    expect("Space autorepeat cannot complete a pair", ViewMode::SurfaceVoxels, true, true);
    press(SDLK_SPACE, 6.30);
    expect("a Space after the window starts a new pair", ViewMode::SurfaceVoxels, true, true);
    press(SDLK_SPACE, 6.46);
    expect("a valid pair in walking enters Fly and cancels jump", ViewMode::SurfaceVoxels, false, false);

    startOnSurface(true);
    press(SDLK_SPACE, 7.00);
    engine::world::queueOrbitalTimeWarpDuration(world, 86400.0);
    input::applySurfaceKeyboardMovement(window, world, desktopInput, 0.016);
    expect("orbital frame outside the event router cancels jump", ViewMode::OrbitalGlobe, true, false);
    press(SDLK_ESCAPE, 7.08);
    press(SDLK_SPACE, 7.16);
    expect("first Space after a non-keyboard departure jumps", ViewMode::SurfaceVoxels, true, true);

    return passed;
}

} // namespace derivean::application::test
