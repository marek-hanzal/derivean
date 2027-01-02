// Cohesive sandbox SDL input handler (275 lines): owns pointer lock, keyboard hotkeys, Surface Inspector
// click-to-pick routing, mouse wheel cruise scaling, and camera look deltas for SandboxApplication.
#include "application/service/SandboxApplication.hpp"

#include "device/fn/WindowViewportMetrics.hpp"

#include <string>

namespace derivean::sandbox {

void SandboxApplication::acquirePointerLock(SDL_Window* window) noexcept {
    if (pointerLocked_ || surfaceInspectorVisible_ || window == nullptr) {
        return;
    }
    if (!SDL_SetWindowRelativeMouseMode(window, true)) {
        return;
    }
    pointerLocked_ = true;
    if (userInterfaceInitialized_) {
        userInterface_.setPointerLockActive(true);
    }
}

void SandboxApplication::releasePointerLock(SDL_Window* window) noexcept {
    if (pointerLocked_ && window != nullptr) {
        SDL_SetWindowRelativeMouseMode(window, false);
    }
    pointerLocked_ = false;
    if (userInterfaceInitialized_) {
        userInterface_.setPointerLockActive(false);
    }
}

engine::surfaceExplorer::SurfaceMotion SandboxApplication::buildActiveSurfaceMotion() const noexcept {
    const auto isHeld = [this](SDL_Scancode scancode) noexcept {
        const auto index = static_cast<std::size_t>(scancode);
        return index < heldScancodes_.size() && heldScancodes_[index];
    };
    const double ascend = isHeld(SDL_SCANCODE_SPACE) ? 1.0 : 0.0;
    const double descend = (isHeld(SDL_SCANCODE_LCTRL) || isHeld(SDL_SCANCODE_RCTRL)) ? 1.0 : 0.0;
    return engine::surfaceExplorer::SurfaceMotion{
        .forward = (isHeld(SDL_SCANCODE_W) ? 1.0 : 0.0) - (isHeld(SDL_SCANCODE_S) ? 1.0 : 0.0),
        .lateral = (isHeld(SDL_SCANCODE_D) ? 1.0 : 0.0) - (isHeld(SDL_SCANCODE_A) ? 1.0 : 0.0),
        .accelerated = isHeld(SDL_SCANCODE_LSHIFT) || isHeld(SDL_SCANCODE_RSHIFT),
        .jump = pendingSurfaceJump_,
        .vertical = ascend - descend,
        .cruiseMetersPerSecond = world_.cruiseMetersPerSecond(),
    };
}

void SandboxApplication::handleInteractiveKeyDown(const SDL_KeyboardEvent& keyEvent, SDL_Window* window,
                                                  bool hideUserInterface, bool& runningInOut) {
    const SDL_Keycode key = keyEvent.key;
    if (key == SDLK_ESCAPE) {
        if (surfaceInspectorVisible_) {
            closeSurfaceInspector();
        } else if (pointerLocked_) {
            releasePointerLock(window);
        } else {
            runningInOut = false;
        }
        return;
    }
    if (key == SDLK_SPACE && !keyEvent.repeat) {
        constexpr std::uint64_t doubleTapWindowNanoseconds = 380'000'000U;
        const std::uint64_t nowNanoseconds = keyEvent.timestamp == 0U ? SDL_GetTicksNS() : keyEvent.timestamp;
        if (lastSpacePressNanoseconds_ > 0U && nowNanoseconds >= lastSpacePressNanoseconds_ &&
            nowNanoseconds - lastSpacePressNanoseconds_ <= doubleTapWindowNanoseconds) {
            reportWorldOutcome(world_.toggleFlight());
            lastSpacePressNanoseconds_ = 0U;
            pendingSurfaceJump_ = false;
            synchronizeInterface();
        } else {
            lastSpacePressNanoseconds_ = nowNanoseconds;
            if (!world_.explorer().flying) {
                pendingSurfaceJump_ = true;
            }
        }
        return;
    }

    constexpr double arrowTurnRadians = 0.08;
    const bool allowRepeat = key == SDLK_LEFT || key == SDLK_RIGHT || key == SDLK_UP || key == SDLK_DOWN ||
                             key == SDLK_LEFTBRACKET || key == SDLK_RIGHTBRACKET;
    if (keyEvent.repeat && !allowRepeat) {
        return;
    }

    const bool hasCommandModifiers = (keyEvent.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT | SDL_KMOD_CTRL)) != 0U;

    if (!hasCommandModifiers && key >= SDLK_1 && key <= SDLK_9) {
        const auto sceneIndex = static_cast<std::size_t>(key - SDLK_1);
        if (sceneIndex < sandboxSceneCount && world_.selectScene(sceneIndex)) {
            surfaceInspectorVisible_ = false;
            surfaceInspectionReport_.reset();
            ++surfaceInspectionReportRevision_;
            synchronizeInterface();
            showToast("Teleported to " + std::string(world_.activeSceneDescriptor().displayName));
        }
        return;
    }
    if (!hasCommandModifiers && key == SDLK_0 && sandboxSceneCount >= 10U) {
        if (world_.selectScene(9U)) {
            surfaceInspectorVisible_ = false;
            surfaceInspectionReport_.reset();
            ++surfaceInspectionReportRevision_;
            synchronizeInterface();
            showToast("Teleported to " + std::string(world_.activeSceneDescriptor().displayName));
        }
        return;
    }

    switch (key) {
    case SDLK_I:
        if (!hasCommandModifiers) {
            toggleSurfaceInspector(window);
        }
        break;
    case SDLK_TAB:
        if (!hasCommandModifiers && !hideUserInterface && userInterfaceInitialized_) {
            userInterface_.setDrawerVisible(!userInterface_.drawerVisible());
        }
        break;
    case SDLK_F:
        if (!hasCommandModifiers) {
            reportWorldOutcome(world_.cycleFlashlightMode());
            synchronizeInterface();
        }
        break;
    case SDLK_P:
        if (!hasCommandModifiers) {
            reportWorldOutcome(world_.toggleLiveTime());
            synchronizeInterface();
        }
        break;
    case SDLK_R:
        if (!hasCommandModifiers) {
            reportWorldOutcome(world_.resetActiveScenePose());
            synchronizeInterface();
        }
        break;
    case SDLK_T:
        if (!hasCommandModifiers) {
            reportWorldOutcome(world_.advanceSolarTimeSeconds(3600.0));
            synchronizeInterface();
        }
        break;
    case SDLK_F4:
        if (!hasCommandModifiers) {
            reportWorldOutcome(world_.toggleClayGeometryMode());
            synchronizeInterface();
            showToast(world_.clayGeometryMode() ? "Clay mode: On" : "Clay mode: Off");
        }
        break;
    case SDLK_F12:
        if (!hasCommandModifiers) {
            triggerInteractiveScreenshot(hideUserInterface);
        }
        break;
    case SDLK_LEFTBRACKET:
        reportWorldOutcome(world_.adjustCruiseSpeed(-1.0));
        synchronizeInterface();
        break;
    case SDLK_RIGHTBRACKET:
        reportWorldOutcome(world_.adjustCruiseSpeed(1.0));
        synchronizeInterface();
        break;
    case SDLK_LEFT:
        reportWorldOutcome(world_.turn(-arrowTurnRadians, 0.0));
        break;
    case SDLK_RIGHT:
        reportWorldOutcome(world_.turn(arrowTurnRadians, 0.0));
        break;
    case SDLK_UP:
        reportWorldOutcome(world_.turn(0.0, arrowTurnRadians));
        break;
    case SDLK_DOWN:
        reportWorldOutcome(world_.turn(0.0, -arrowTurnRadians));
        break;
    default:
        break;
    }
}

void SandboxApplication::handleInteractiveEvent(const SDL_Event& event, SDL_Window* window, bool hideUserInterface,
                                                bool& runningInOut) {
    if (event.type == SDL_EVENT_QUIT || event.type == SDL_EVENT_WINDOW_CLOSE_REQUESTED) {
        runningInOut = false;
        return;
    }
    if (event.type == SDL_EVENT_WINDOW_FOCUS_LOST || event.type == SDL_EVENT_WINDOW_MINIMIZED ||
        event.type == SDL_EVENT_WINDOW_HIDDEN) {
        releasePointerLock(window);
        heldScancodes_.reset();
        pendingSurfaceJump_ = false;
        if (drawerCapturedPointer_ && userInterfaceInitialized_) {
            userInterface_.processMouseButton(0, false);
        }
        drawerCapturedPointer_ = false;
        return;
    }
    if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED || event.type == SDL_EVENT_WINDOW_RESIZED ||
        event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED) {
        if (const auto viewport = render::device::readWindowViewport(window); viewport && userInterfaceInitialized_) {
            userInterface_.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                                          render::device::computeWindowPixelDensity(*viewport));
        }
        return;
    }
    if (event.type == SDL_EVENT_KEY_DOWN) {
        const auto scancodeIndex = static_cast<std::size_t>(event.key.scancode);
        if (scancodeIndex < heldScancodes_.size()) {
            heldScancodes_.set(scancodeIndex);
        }
        handleInteractiveKeyDown(event.key, window, hideUserInterface, runningInOut);
        return;
    }
    if (event.type == SDL_EVENT_KEY_UP) {
        const auto scancodeIndex = static_cast<std::size_t>(event.key.scancode);
        if (scancodeIndex < heldScancodes_.size()) {
            heldScancodes_.reset(scancodeIndex);
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        if (pointerLocked_) {
            constexpr double radiansPerMouseUnit = 0.0025;
            reportWorldOutcome(world_.turn(static_cast<double>(event.motion.xrel) * radiansPerMouseUnit,
                                           -static_cast<double>(event.motion.yrel) * radiansPerMouseUnit));
        } else if (userInterfaceInitialized_) {
            userInterface_.processPointerMotion(event.motion.x, event.motion.y);
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && event.button.button == SDL_BUTTON_LEFT) {
        if (pointerLocked_) {
            return;
        }
        const bool insideInteractiveUi =
            userInterfaceInitialized_ &&
            (userInterface_.isPointInsideDrawer(event.button.x, hideUserInterface) ||
             (surfaceInspectorVisible_ &&
              userInterface_.isPointInsideSurfaceInspector(event.button.x, event.button.y, hideUserInterface)));
        if (insideInteractiveUi) {
            drawerCapturedPointer_ = true;
            userInterface_.processPointerMotion(event.button.x, event.button.y);
            userInterface_.processMouseButton(0, true);
        } else if (surfaceInspectorVisible_) {
            inspectSurfaceAtLogicalPoint(event.button.x, event.button.y, hideUserInterface);
        } else {
            acquirePointerLock(window);
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_UP && event.button.button == SDL_BUTTON_LEFT) {
        if (drawerCapturedPointer_ && userInterfaceInitialized_) {
            userInterface_.processPointerMotion(event.button.x, event.button.y);
            userInterface_.processMouseButton(0, false);
            drawerCapturedPointer_ = false;
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        const float wheelDelta = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (!pointerLocked_ && userInterfaceInitialized_ &&
            userInterface_.isPointInsideDrawer(event.wheel.mouse_x, hideUserInterface)) {
            userInterface_.processMouseWheel(wheelDelta);
        } else {
            reportWorldOutcome(world_.adjustCruiseSpeed(static_cast<double>(wheelDelta)));
            synchronizeInterface();
        }
    }
}

} // namespace derivean::sandbox
