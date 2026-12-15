#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::releaseSurfacePointerLock() noexcept {
    if (surfaceLookCaptured_ && window_ != nullptr) {
        SDL_SetWindowRelativeMouseMode(window_, false);
    }
    surfaceLookCaptured_ = false;
    surfaceRightDragging_ = false;
    if (document_ != nullptr) {
        show(*document_, "crosshair", false);
    }
}

engine::surfaceExplorer::SurfaceMotion DiagnosticHud::consumeSurfaceMotion() noexcept {
    const bool jump = std::exchange(pendingSurfaceJump_, false);
    if (!interactive_ || !context_ || !surfaceModeActive_ || surfaceFlatMap_ || setupVisible_ || helpVisible_ ||
        input::editing(*context_)) {
        return {};
    }
    const auto held = [&](SDL_Scancode code) noexcept {
        return heldKeys_.test(static_cast<std::size_t>(code));
    };
    const double ascend = (held(SDL_SCANCODE_SPACE) || held(SDL_SCANCODE_E)) ? 1.0 : 0.0;
    const double descend =
        (held(SDL_SCANCODE_LCTRL) || held(SDL_SCANCODE_RCTRL) || held(SDL_SCANCODE_Q) || held(SDL_SCANCODE_C)) ? 1.0
                                                                                                               : 0.0;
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
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (!surfaceLookCaptured_) {
            movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        }
        if (surfaceLookCaptured_ || isPointerOverPlanetCanvas(event.wheel.mouse_x, event.wheel.mouse_y)) {
            if (planet_) {
                static_cast<void>(planet_->adjustSurfaceCruiseSpeed(static_cast<double>(amount)));
            }
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        if (surfaceLookCaptured_) {
            if (planet_) {
                static_cast<void>(planet_->turnSurface(static_cast<double>(event.motion.xrel) * radiansPerMouseUnit,
                                                       -static_cast<double>(event.motion.yrel) * radiansPerMouseUnit));
            }
            return;
        }
        const SDL_FPoint point{event.motion.x, event.motion.y};
        if (surfaceRightDragging_) {
            if (planet_) {
                const double deltaHorizontal =
                    static_cast<double>(point.x - lastPosition_.x) * static_cast<double>(displayDensityScale_);
                const double deltaVertical =
                    static_cast<double>(point.y - lastPosition_.y) * static_cast<double>(displayDensityScale_);
                static_cast<void>(
                    planet_->turnSurface(deltaHorizontal * radiansPerMouseUnit, -deltaVertical * radiansPerMouseUnit));
            }
            lastPosition_ = point;
            return;
        }
        movePointer(point.x, point.y);
        return;
    }

    if (event.button.button == SDL_BUTTON_RIGHT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && !surfaceLookCaptured_) {
            movePointer(point.x, point.y);
            if (isPointerOverPlanetCanvas(point.x, point.y)) {
                document_->Focus();
                surfaceRightDragging_ = true;
                lastPosition_ = point;
            }
        } else if (event.type == SDL_EVENT_MOUSE_BUTTON_UP) {
            surfaceRightDragging_ = false;
            movePointer(point.x, point.y);
        }
        return;
    }

    if (event.button.button == SDL_BUTTON_LEFT && !surfaceLookCaptured_) {
        const SDL_FPoint point{event.button.x, event.button.y};
        movePointer(point.x, point.y);
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (isPointerOverPlanetCanvas(point.x, point.y) && window_ != nullptr) {
                document_->Focus();
                if (SDL_SetWindowRelativeMouseMode(window_, true)) {
                    cancelPointerInteractions(true);
                    surfaceLookCaptured_ = true;
                    show(*document_, "crosshair", true);
                }
            } else {
                handleInterfaceLeftButtonDown(event.button);
            }
        } else {
            handleInterfaceLeftButtonUp(event.button);
        }
    }
}

} // namespace derivean::application::ui
