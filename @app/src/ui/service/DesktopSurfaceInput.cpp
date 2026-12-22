#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::acquireSurfacePointerLock(bool allowWithInspector) noexcept {
    if (!interactive_ || !surfaceModeActive_ || surfaceMapOverlayOpen_ || setupVisible_ || helpVisible_ ||
        homeMenuVisible_ || (!allowWithInspector && inspectorVisible()) || surfaceLookCaptured_ || window_ == nullptr) {
        return;
    }
    const bool hiddenWindow = (SDL_GetWindowFlags(window_) & SDL_WINDOW_HIDDEN) != 0U;
    if (!hiddenWindow && !SDL_SetWindowRelativeMouseMode(window_, true)) {
        return;
    }
    cancelPointerInteractions(true);
    surfaceLookCaptured_ = true;
}

void DiagnosticHud::releaseSurfacePointerLock() noexcept {
    if (surfaceLookCaptured_ && window_ != nullptr) {
        const bool hiddenWindow = (SDL_GetWindowFlags(window_) & SDL_WINDOW_HIDDEN) != 0U;
        if (!hiddenWindow) {
            SDL_SetWindowRelativeMouseMode(window_, false);
        }
    }
    surfaceLookCaptured_ = false;
}

engine::surfaceExplorer::SurfaceMotion DiagnosticHud::consumeSurfaceMotion() noexcept {
    const bool jump = std::exchange(pendingSurfaceJump_, false);
    if (!interactive_ || !context_ || !surfaceModeActive_ || surfaceMapOverlayOpen_ || setupVisible_ || helpVisible_ ||
        homeMenuVisible_ || input::editing(*context_)) {
        return {};
    }
    const auto held = [&](SDL_Scancode code) noexcept {
        const auto index = static_cast<std::size_t>(code);
        return index < heldKeys_.size() && heldKeys_[index];
    };
    const double ascend = held(SDL_SCANCODE_SPACE) ? 1.0 : 0.0;
    const double descend = (held(SDL_SCANCODE_LCTRL) || held(SDL_SCANCODE_RCTRL)) ? 1.0 : 0.0;
    return engine::surfaceExplorer::SurfaceMotion{
        .forward = (held(SDL_SCANCODE_W) ? 1.0 : 0.0) - (held(SDL_SCANCODE_S) ? 1.0 : 0.0),
        .lateral = (held(SDL_SCANCODE_D) ? 1.0 : 0.0) - (held(SDL_SCANCODE_A) ? 1.0 : 0.0),
        .accelerated = held(SDL_SCANCODE_LSHIFT) || held(SDL_SCANCODE_RSHIFT),
        .jump = jump,
        .vertical = ascend - descend,
        .cruiseMetersPerSecond =
            planet_ ? planet_->surfaceState().cruiseMetersPerSecond : engine::surfaceExplorer::flightMetersPerSecond,
    };
}

void DiagnosticHud::handleSurfacePointer(const SDL_Event& event) {
    constexpr double radiansPerMouseUnit = 0.0025;
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        if (!surfaceLookCaptured_) {
            const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
            movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
            if (!isPointerOverPlanetCanvas(event.wheel.mouse_x, event.wheel.mouse_y)) {
                context_->ProcessMouseWheel(-amount, 0);
            }
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        if (surfaceLookCaptured_) {
            if (planet_) {
                if (const auto turned =
                        planet_->turnSurface(static_cast<double>(event.motion.xrel) * radiansPerMouseUnit,
                                             -static_cast<double>(event.motion.yrel) * radiansPerMouseUnit);
                    !turned) {
                    setFeedback(turned.error());
                }
            }
            return;
        }
        movePointer(event.motion.x, event.motion.y);
        return;
    }

    if (event.button.button == SDL_BUTTON_LEFT && !surfaceLookCaptured_) {
        const SDL_FPoint point{event.button.x, event.button.y};
        movePointer(point.x, point.y);
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (isPointerOverPlanetCanvas(point.x, point.y)) {
                document_->Focus();
                acquireSurfacePointerLock(true);
            } else {
                handleInterfaceLeftButtonDown(event.button);
            }
        } else {
            handleInterfaceLeftButtonUp(event.button);
        }
    }
}

void DiagnosticHud::handleSurfaceKeyboard(const SDL_KeyboardEvent& event) {
    if (!planet_) {
        return;
    }
    const auto reportIfFailed = [this](const PlanetControl::Result& result) {
        if (!result) {
            setFeedback(result.error());
        }
    };
    const SDL_Keycode key = event.key;
    constexpr double arrowTurnRadians = 0.08;
    if (key == SDLK_SPACE) {
        if (event.repeat) {
            return;
        }
        constexpr std::uint64_t doublePressWindowNanoseconds = 380'000'000U;
        const std::uint64_t now = event.timestamp == 0U ? SDL_GetTicksNS() : event.timestamp;
        if (lastSurfaceSpaceNanoseconds_ > 0U && now >= lastSurfaceSpaceNanoseconds_ &&
            now - lastSurfaceSpaceNanoseconds_ <= doublePressWindowNanoseconds) {
            reportIfFailed(planet_->toggleSurfaceFlight());
            lastSurfaceSpaceNanoseconds_ = 0U;
            pendingSurfaceJump_ = false;
        } else {
            lastSurfaceSpaceNanoseconds_ = now;
            if (!planet_->surfaceState().explorer.flying) {
                pendingSurfaceJump_ = true;
            }
        }
        return;
    }
    const bool isFlightContinuousAdjustKey = key == SDLK_LEFT || key == SDLK_RIGHT || key == SDLK_UP ||
                                             key == SDLK_DOWN || key == SDLK_LEFTBRACKET || key == SDLK_RIGHTBRACKET;
    if (event.repeat && !isFlightContinuousAdjustKey) {
        return;
    }
    if ((event.mod & SDL_KMOD_CTRL) != 0U && !isFlightContinuousAdjustKey) {
        return;
    }
    switch (key) {
    case SDLK_F:
        reportIfFailed(planet_->cycleSurfaceFlashlightMode());
        break;
    case SDLK_G:
        activate("grid");
        break;
    case SDLK_P:
        reportIfFailed(planet_->toggleSurfaceLiveTime());
        break;
    case SDLK_COMMA:
        reportIfFailed(planet_->stepSurfaceDayTimeJumpPreset(-1));
        break;
    case SDLK_PERIOD:
        reportIfFailed(planet_->stepSurfaceDayTimeJumpPreset(1));
        break;
    case SDLK_T:
        reportIfFailed(planet_->jumpSurfaceDayTime());
        break;
    case SDLK_LEFTBRACKET:
        reportIfFailed(planet_->adjustSurfaceCruiseSpeed(-1.0));
        break;
    case SDLK_RIGHTBRACKET:
        reportIfFailed(planet_->adjustSurfaceCruiseSpeed(1.0));
        break;
    case SDLK_LEFT:
        reportIfFailed(planet_->turnSurface(-arrowTurnRadians, 0.0));
        break;
    case SDLK_RIGHT:
        reportIfFailed(planet_->turnSurface(arrowTurnRadians, 0.0));
        break;
    case SDLK_UP:
        reportIfFailed(planet_->turnSurface(0.0, arrowTurnRadians));
        break;
    case SDLK_DOWN:
        reportIfFailed(planet_->turnSurface(0.0, -arrowTurnRadians));
        break;
    default:
        break;
    }
}

} // namespace derivean::application::ui
