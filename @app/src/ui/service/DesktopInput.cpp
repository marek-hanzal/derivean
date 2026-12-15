// Cohesive DiagnosticHud pointer and SDL event router (~275 lines): owns surface pointer-lock/look, orbital
// globe drag/zoom, interactive control hit-testing, and window focus/resize lifecycle handling.
#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <cmath>
#include <numbers>
#include <string_view>
#include <utility>

namespace derivean::application::ui {
namespace {

[[nodiscard]] bool isOverInteractiveControl(const Rml::Element* hovered) noexcept {
    for (const Rml::Element* current = hovered; current != nullptr; current = current->GetParentNode()) {
        const std::string_view tag = current->GetTagName();
        if (tag == "button" || tag == "input" || tag == "select" || tag == "label" || tag == "a") {
            return true;
        }
        const std::string_view identifier = current->GetId();
        if (identifier == "header" || identifier == "details" || identifier == "timeline" || identifier == "setup" ||
            identifier == "guide" || identifier == "navigation") {
            return true;
        }
    }
    return false;
}

[[nodiscard]] bool isPointInViewport(const SDL_Rect& viewport, float horizontal, float vertical,
                                     float displayDensityScale) noexcept {
    if (viewport.w <= 0 || viewport.h <= 0) {
        return false;
    }
    const int pixelX = static_cast<int>(std::lround(horizontal * displayDensityScale));
    const int pixelY = static_cast<int>(std::lround(vertical * displayDensityScale));
    return pixelX >= viewport.x && pixelX < viewport.x + viewport.w && pixelY >= viewport.y &&
           pixelY < viewport.y + viewport.h;
}

} // namespace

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

void DiagnosticHud::movePointer(float horizontal, float vertical) {
    const int x = static_cast<int>(std::lround(horizontal * displayDensityScale_));
    const int y = static_cast<int>(std::lround(vertical * displayDensityScale_));
    context_->ProcessMouseMove(x, y, input::modifiers(SDL_GetModState()));
}

void DiagnosticHud::handleSurfacePointer(const SDL_Event& event) {
    const auto overViewportCanvas = [&](float horizontal, float vertical) {
        return globeAvailable_ && !setupVisible_ && !helpVisible_ &&
               isPointInViewport(planetViewport(), horizontal, vertical, displayDensityScale_) &&
               !isOverInteractiveControl(context_->GetHoverElement());
    };
    constexpr double radiansPerMouseUnit = 0.0025;

    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (!surfaceLookCaptured_) {
            movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        }
        if (surfaceLookCaptured_ || overViewportCanvas(event.wheel.mouse_x, event.wheel.mouse_y)) {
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
                const double deltaX =
                    static_cast<double>(point.x - lastPosition_.x) * static_cast<double>(displayDensityScale_);
                const double deltaY =
                    static_cast<double>(point.y - lastPosition_.y) * static_cast<double>(displayDensityScale_);
                static_cast<void>(planet_->turnSurface(deltaX * radiansPerMouseUnit, -deltaY * radiansPerMouseUnit));
            }
            lastPosition_ = point;
            return;
        }
        movePointer(point.x, point.y);
        return;
    }

    if (event.button.button == SDL_BUTTON_RIGHT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (!surfaceLookCaptured_) {
                movePointer(point.x, point.y);
                if (overViewportCanvas(point.x, point.y)) {
                    document_->Focus();
                    surfaceRightDragging_ = true;
                    lastPosition_ = point;
                }
            }
        } else if (event.type == SDL_EVENT_MOUSE_BUTTON_UP) {
            surfaceRightDragging_ = false;
            movePointer(point.x, point.y);
        }
        return;
    }

    if (event.button.button == SDL_BUTTON_LEFT) {
        if (surfaceLookCaptured_) {
            return;
        }
        const SDL_FPoint point{event.button.x, event.button.y};
        movePointer(point.x, point.y);
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (overViewportCanvas(point.x, point.y) && window_ != nullptr) {
                document_->Focus();
                if (SDL_SetWindowRelativeMouseMode(window_, true)) {
                    surfaceLookCaptured_ = true;
                    show(*document_, "crosshair", true);
                }
            } else {
                const auto* hover = context_->GetHoverElement();
                if (event.button.clicks > 1 && hover && hover->IsClassSet("single")) {
                    return;
                }
                context_->ProcessMouseButtonDown(0, input::modifiers(SDL_GetModState()));
            }
        } else {
            context_->ProcessMouseButtonUp(0, input::modifiers(SDL_GetModState()));
        }
    }
}

void DiagnosticHud::handlePointer(const SDL_Event& event) {
    if (!interactive_ || !context_ || !document_) {
        return;
    }
    if (surfaceModeActive_ && !surfaceFlatMap_ && !setupVisible_ && !helpVisible_) {
        handleSurfacePointer(event);
        return;
    }
    const auto overPlanet = [&](float horizontal, float vertical) {
        return globeAvailable_ && !setupVisible_ && !helpVisible_ &&
               isPointInViewport(planetViewport(), horizontal, vertical, displayDensityScale_) &&
               !isOverInteractiveControl(context_->GetHoverElement());
    };

    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (overPlanet(event.wheel.mouse_x, event.wheel.mouse_y)) {
            zoom(std::pow(1.16, static_cast<double>(amount)));
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
    } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const SDL_FPoint point{event.motion.x, event.motion.y};
        if (dragOrigin_) {
            if (std::hypot(point.x - dragOrigin_->x, point.y - dragOrigin_->y) > 3.0f) {
                dragging_ = true;
            }
            if (dragging_) {
                const double horizontalPixels =
                    static_cast<double>(lastPosition_.x - point.x) * static_cast<double>(displayDensityScale_);
                const double verticalPixels =
                    static_cast<double>(point.y - lastPosition_.y) * static_cast<double>(displayDensityScale_);
                const auto viewport = planetViewport();
                const double radiansPerPixel =
                    std::numbers::pi / static_cast<double>(std::max(1, std::min(viewport.w, viewport.h)));
                rotate(horizontalPixels * radiansPerPixel, verticalPixels * radiansPerPixel);
                lastPosition_ = point;
                return;
            }
        }
        movePointer(point.x, point.y);
    } else if (event.button.button == SDL_BUTTON_LEFT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        movePointer(point.x, point.y);
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (overPlanet(point.x, point.y)) {
                document_->Focus();
                dragOrigin_ = lastPosition_ = point;
                dragging_ = false;
            } else {
                const auto* hover = context_->GetHoverElement();
                if (event.button.clicks > 1 && hover && hover->IsClassSet("single")) {
                    return;
                }
                context_->ProcessMouseButtonDown(0, input::modifiers(SDL_GetModState()));
            }
        } else if (dragOrigin_) {
            dragOrigin_.reset();
            if (!dragging_ && overPlanet(point.x, point.y)) {
                selectPlace(point.x, point.y);
            }
            dragging_ = false;
        } else {
            context_->ProcessMouseButtonUp(0, input::modifiers(SDL_GetModState()));
        }
    }
}

void DiagnosticHud::handleEvent(const SDL_Event& event) {
    if ((event.type == SDL_EVENT_KEY_DOWN || event.type == SDL_EVENT_KEY_UP) &&
        event.key.scancode > SDL_SCANCODE_UNKNOWN && event.key.scancode < SDL_SCANCODE_COUNT) {
        heldKeys_.set(static_cast<std::size_t>(event.key.scancode), event.type == SDL_EVENT_KEY_DOWN);
    }
    switch (event.type) {
    case SDL_EVENT_QUIT:
    case SDL_EVENT_WINDOW_CLOSE_REQUESTED:
        releaseSurfacePointerLock();
        requestQuit();
        break;
    case SDL_EVENT_KEY_DOWN:
        handleKeyboard(event.key);
        break;
    case SDL_EVENT_TEXT_INPUT:
        if (event.text.text && input::editing(*context_)) {
            context_->ProcessTextInput(Rml::String(event.text.text));
        }
        break;
    case SDL_EVENT_MOUSE_MOTION:
    case SDL_EVENT_MOUSE_BUTTON_DOWN:
    case SDL_EVENT_MOUSE_BUTTON_UP:
    case SDL_EVENT_MOUSE_WHEEL:
        handlePointer(event);
        break;
    case SDL_EVENT_WINDOW_RESIZED:
    case SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED:
    case SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED:
        dragOrigin_.reset();
        dragging_ = false;
        surfaceRightDragging_ = false;
        if (planet_) {
            planet_->invalidatePresentation();
        }
        break;
    case SDL_EVENT_WINDOW_MOUSE_LEAVE:
        if (context_ && !surfaceLookCaptured_) {
            context_->ProcessMouseLeave();
        }
        break;
    case SDL_EVENT_WINDOW_FOCUS_LOST:
    case SDL_EVENT_WINDOW_MINIMIZED:
    case SDL_EVENT_WINDOW_HIDDEN:
        dragOrigin_.reset();
        dragging_ = false;
        heldKeys_.reset();
        pendingSurfaceJump_ = false;
        releaseSurfacePointerLock();
        if (document_) {
            document_->Focus();
        }
        break;
    default:
        break;
    }
}

} // namespace derivean::application::ui
