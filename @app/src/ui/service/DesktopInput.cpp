#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <cmath>
#include <numbers>

namespace derivean::application::ui {

void DiagnosticHud::movePointer(float horizontal, float vertical) {
    const int x = static_cast<int>(std::lround(horizontal * displayDensityScale_));
    const int y = static_cast<int>(std::lround(vertical * displayDensityScale_));
    context_->ProcessMouseMove(x, y, input::modifiers(SDL_GetModState()));
}

void DiagnosticHud::handlePointer(const SDL_Event& event) {
    if (!interactive_ || !context_ || !document_) {
        return;
    }
    const auto overPlanet = [&] {
        const auto* hover = context_->GetHoverElement();
        return globeAvailable_ && !setupVisible_ && !helpVisible_ && hover && hover->GetId() == "stage";
    };

    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (overPlanet()) {
            zoom(std::pow(1.16, static_cast<double>(amount)));
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
    } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const SDL_FPoint point{event.motion.x, event.motion.y};
        movePointer(point.x, point.y);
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
            }
        }
    } else if (event.button.button == SDL_BUTTON_LEFT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        movePointer(point.x, point.y);
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (overPlanet()) {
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
            if (!dragging_ && overPlanet()) {
                selectPlace(point.x, point.y);
            }
        } else {
            context_->ProcessMouseButtonUp(0, input::modifiers(SDL_GetModState()));
        }
    }
}

void DiagnosticHud::handleEvent(const SDL_Event& event) {
    switch (event.type) {
    case SDL_EVENT_QUIT:
    case SDL_EVENT_WINDOW_CLOSE_REQUESTED:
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
        if (planet_) {
            planet_->invalidatePresentation();
        }
        break;
    case SDL_EVENT_WINDOW_MOUSE_LEAVE:
        if (context_) {
            context_->ProcessMouseLeave();
        }
        break;
    case SDL_EVENT_WINDOW_FOCUS_LOST:
    case SDL_EVENT_WINDOW_MINIMIZED:
    case SDL_EVENT_WINDOW_HIDDEN:
        dragOrigin_.reset();
        if (document_) {
            document_->Focus();
        }
        break;
    default:
        break;
    }
}

} // namespace derivean::application::ui
