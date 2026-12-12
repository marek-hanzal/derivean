#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL.h>
#include <cstdio>
#include <utility>

namespace derivean::application {

bool handleHudVisibility(const SDL_Event& event, ui::DiagnosticHud& inspector) {
    if (event.type != SDL_EVENT_KEY_DOWN || event.key.key != SDLK_F1) {
        return false;
    }
    if (!event.key.repeat) {
        inspector.setVisible(!inspector.visible());
    }
    return true;
}

std::optional<orbit::DesktopTimeControl> handlePlanetSurfaceInput(const SDL_Event& event, SDL_Window* window,
                                                                  ui::DiagnosticHud& inspector,
                                                                  engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                                  PlanetSurfaceInput& input, bool navigationOpen) {
    using Action = orbit::DesktopTimeControl::Action;
    using namespace engine::surfaceExplorer;
    if (event.type == SDL_EVENT_KEY_UP || event.type == SDL_EVENT_KEY_DOWN) {
        if (event.key.scancode > SDL_SCANCODE_UNKNOWN && event.key.scancode < SDL_SCANCODE_COUNT) {
            input.heldKeys.set(event.key.scancode, event.type == SDL_EVENT_KEY_DOWN);
        }
    }
    switch (event.type) {
    case SDL_EVENT_QUIT:
    case SDL_EVENT_WINDOW_CLOSE_REQUESTED:
        input.running = false;
        break;
    case SDL_EVENT_WINDOW_FOCUS_GAINED:
        input.heldModifiers = SDL_GetModState();
        break;
    case SDL_EVENT_WINDOW_FOCUS_LOST:
        input.heldKeys.reset();
        input.heldModifiers = SDL_KMOD_NONE;
        input.lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
        input.jump = false;
        SDL_SetWindowRelativeMouseMode(window, false);
        input.lookCaptured = false;
        input.recaptureAfterInspection = false;
        break;
    case SDL_EVENT_MOUSE_MOTION:
        if (input.lookCaptured) {
            constexpr double radiansPerMouseUnit = 0.0025;
            turnSurfaceExplorer(explorer, event.motion.xrel * radiansPerMouseUnit,
                                -event.motion.yrel * radiansPerMouseUnit);
        } else {
            inspector.processMouseMotion(event.motion.x, event.motion.y);
        }
        break;
    case SDL_EVENT_MOUSE_WHEEL: {
        const float wheel = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (input.lookCaptured && explorer.flying) {
            input.cruiseMetersPerSecond = adjustSurfaceFlightSpeed(input.cruiseMetersPerSecond, wheel);
        } else if (!input.lookCaptured) {
            inspector.processPlanetSurfaceHudWheel(event.wheel.mouse_x, event.wheel.mouse_y, wheel);
        }
        break;
    }
    case SDL_EVENT_MOUSE_BUTTON_DOWN:
        if (input.lookCaptured && event.button.button == SDL_BUTTON_LEFT &&
            (input.heldModifiers & SDL_KMOD_SHIFT) != 0) {
            input.teleportRequested = true;
        }
        if (!input.lookCaptured && event.button.button == SDL_BUTTON_LEFT &&
            !inspector.processMouseButtonDown(event.button.x, event.button.y, 0)) {
            input.lookCaptured = SDL_SetWindowRelativeMouseMode(window, true);
            if (!input.lookCaptured) {
                std::fprintf(stderr, "[surface] Mouse capture failed: %s\n", SDL_GetError());
            }
        }
        break;
    case SDL_EVENT_MOUSE_BUTTON_UP:
        if (!input.lookCaptured && event.button.button == SDL_BUTTON_LEFT) {
            inspector.processMouseButtonUp(event.button.x, event.button.y, 0);
        }
        break;
    case SDL_EVENT_KEY_UP:
        input.heldModifiers = event.key.mod;
        break;
    case SDL_EVENT_KEY_DOWN:
        input.heldModifiers = event.key.mod;
        if (event.key.repeat) {
            break;
        }
        if (event.key.key == SDLK_ESCAPE) {
            SDL_SetWindowRelativeMouseMode(window, false);
            input.lookCaptured = false;
            input.recaptureAfterInspection = false;
        } else if (event.key.key == SDLK_SPACE && input.lookCaptured) {
            constexpr std::uint64_t doublePressWindowNanoseconds = 300'000'000U;
            const auto now = event.key.timestamp == 0 ? SDL_GetTicksNS() : event.key.timestamp;
            if (now >= input.lastSpaceAtNanoseconds &&
                now - input.lastSpaceAtNanoseconds <= doublePressWindowNanoseconds) {
                toggleSurfaceFlight(explorer);
                input.lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
                input.jump = false;
            } else {
                input.lastSpaceAtNanoseconds = now;
                input.jump = !explorer.flying;
            }
        } else if (event.key.key == SDLK_I && inspector.visible()) {
            inspector.togglePlanetSurfaceInspector();
        } else if (event.key.key == SDLK_G) {
            input.showVoxelGrid = !input.showVoxelGrid;
        } else if (navigationOpen) {
            if (event.key.key == SDLK_R) {
                return orbit::DesktopTimeControl{Action::Reset};
            }
            for (const auto& preset : orbit::desktopTimeJumpPresets) {
                if (preset.shortcut != SDLK_UNKNOWN && event.key.key == preset.shortcut) {
                    return orbit::DesktopTimeControl{Action::Jump, preset.durationSeconds};
                }
            }
        }
        break;
    default:
        break;
    }
    const auto control = inspector.consumePendingTimeControl();
    if (!navigationOpen && control &&
        (control->action == Action::Jump || control->action == Action::SolarDay || control->action == Action::Reset)) {
        return std::nullopt;
    }
    return control;
}

engine::surfaceExplorer::SurfaceMotion readPlanetSurfaceMotion(PlanetSurfaceInput& input) noexcept {
    const bool jump = std::exchange(input.jump, false);
    if (!input.lookCaptured) {
        return {};
    }
    const auto& keyboard = input.heldKeys;
    return {
        .forward = double(keyboard[SDL_SCANCODE_W]) - double(keyboard[SDL_SCANCODE_S]),
        .lateral = double(keyboard[SDL_SCANCODE_D]) - double(keyboard[SDL_SCANCODE_A]),
        .accelerated = keyboard[SDL_SCANCODE_LSHIFT] || keyboard[SDL_SCANCODE_RSHIFT],
        .jump = jump,
        .vertical =
            double(keyboard[SDL_SCANCODE_SPACE]) - double(keyboard[SDL_SCANCODE_LCTRL] || keyboard[SDL_SCANCODE_RCTRL]),
        .cruiseMetersPerSecond = input.cruiseMetersPerSecond,
    };
}

} // namespace derivean::application
