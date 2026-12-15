#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/map/fn/ReleasePointer.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::application::ui {
void DiagnosticHud::movePointer(float horizontal, float vertical) {
    context_->ProcessMouseMove(static_cast<int>(std::lround(horizontal * displayDensityScale_)),
                               static_cast<int>(std::lround(vertical * displayDensityScale_)),
                               input::modifiers(SDL_GetModState()));
}

void DiagnosticHud::handlePointer(const SDL_Event& event) {
    // The old layout can still receive a complete click before the replacement view is submitted.
    if (planet_ && globeAvailable_ && !setupVisible_ && !planet_->presented()) {
        dragOrigin_.reset();
        if (event.type == SDL_EVENT_MOUSE_BUTTON_UP && event.button.button == SDL_BUTTON_LEFT) {
            releasePointer(*context_);
        }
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
            if (!planet_->flightActive()) {
                zoom(std::pow(1.16, amount));
            }
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
    } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const SDL_FPoint point{event.motion.x, event.motion.y};
        movePointer(point.x, point.y);
        if (dragOrigin_) {
            if (std::hypot(point.x - dragOrigin_->x, point.y - dragOrigin_->y) > 3) {
                dragging_ = true;
            }
            if (dragging_) {
                const double horizontalPixels = (lastPosition_.x - point.x) * displayDensityScale_;
                const double verticalPixels = (point.y - lastPosition_.y) * displayDensityScale_;
                if (panning_) {
                    panLocalTerrain(horizontalPixels, verticalPixels);
                } else {
                    const auto viewport = planetViewport();
                    const double radiansPerPixel = std::numbers::pi / std::min(viewport.w, viewport.h);
                    rotate(horizontalPixels * radiansPerPixel, verticalPixels * radiansPerPixel);
                }
                lastPosition_ = point;
            }
        }
    } else if (event.button.button == SDL_BUTTON_LEFT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        movePointer(point.x, point.y);
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (overPlanet()) {
                document_->Focus();
                if (planet_->flightActive()) {
                    if (planet_->inspectorVisible() && planet_->presented()->inspectorVisible) {
                        selectPlace(point.x, point.y);
                    }
                    return;
                }
                dragOrigin_ = lastPosition_ = point;
                dragging_ = false;
                panning_ = planet_ && planet_->localTerrainActive() && (SDL_GetModState() & SDL_KMOD_SHIFT);
            } else {
                const auto* hover = context_->GetHoverElement();
                if (event.button.clicks > 1 && hover && hover->IsClassSet("single")) {
                    return;
                }
                context_->ProcessMouseButtonDown(0, input::modifiers(SDL_GetModState()));
            }
        } else if (dragOrigin_) {
            dragOrigin_.reset();
            if (!dragging_ && !panning_ && overPlanet()) {
                selectPlace(point.x, point.y);
            }
        } else {
            context_->ProcessMouseButtonUp(0, input::modifiers(SDL_GetModState()));
        }
    }
}

void DiagnosticHud::handleEvent(const SDL_Event& event) {
    if (handleFlightEvent(event)) {
        return;
    }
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
        // SDL can deliver a press and release after this event but before the next drawable is prepared.
        dragOrigin_.reset();
        releasePointer(*context_);
        if (planet_) {
            planet_->invalidatePresentation();
        }
        break;
    case SDL_EVENT_WINDOW_MOUSE_LEAVE:
        context_->ProcessMouseLeave();
        break;
    case SDL_EVENT_WINDOW_FOCUS_LOST:
    case SDL_EVENT_WINDOW_MINIMIZED:
    case SDL_EVENT_WINDOW_HIDDEN:
        dragOrigin_.reset();
        releasePointer(*context_);
        document_->Focus();
        break;
    default:
        break;
    }
    synchronizeFlightInput();
}
} // namespace derivean::application::ui
