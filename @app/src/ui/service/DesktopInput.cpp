#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/fn/HitTesting.hpp"
#include "ui/fn/ReleasePointer.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::cancelPointerInteractions(bool releaseContextPointer) {
    dragOrigin_.reset();
    dragButton_.reset();
    dragging_ = false;
    surfaceRightDragging_ = false;
    pressedButtonIdentifier_.clear();
    pressedBannerIdentifier_.clear();
    if (!releaseContextPointer || context_ == nullptr) {
        return;
    }
    if (dispatchingMouseButtonUp_) {
        pendingPointerRelease_ = true;
    } else {
        releasePointer(*context_);
    }
}

void DiagnosticHud::movePointer(float horizontal, float vertical) {
    const int pixelHorizontal = static_cast<int>(std::lround(horizontal * displayDensityScale_));
    const int pixelVertical = static_cast<int>(std::lround(vertical * displayDensityScale_));
    context_->ProcessMouseMove(pixelHorizontal, pixelVertical, input::modifiers(SDL_GetModState()));
}

bool DiagnosticHud::isPointerOverPlanetCanvas(float horizontal, float vertical) const noexcept {
    return globeAvailable_ && !setupVisible_ && !helpVisible_ &&
           isPointInViewport(planetViewport(), horizontal, vertical, displayDensityScale_) &&
           !isOverInteractiveControl(context_->GetHoverElement());
}

void DiagnosticHud::handleInterfaceLeftButtonDown(const SDL_MouseButtonEvent& button) {
    const auto* hovered = context_->GetHoverElement();
    const auto* owningButton = findOwningButton(hovered);
    pressedButtonIdentifier_.clear();
    pressedBannerIdentifier_.clear();
    if (button.clicks > 1 && owningButton != nullptr && owningButton->IsClassSet("single")) {
        return;
    }
    if (owningButton != nullptr && !owningButton->GetId().empty() && !isButtonDisabled(*owningButton)) {
        pressedButtonIdentifier_ = owningButton->GetId();
    } else if (const auto* banner = findDismissibleBanner(hovered); banner != nullptr && banner->IsVisible(true)) {
        pressedBannerIdentifier_ = banner->GetId();
    }
    context_->ProcessMouseButtonDown(0, input::modifiers(SDL_GetModState()));
}

void DiagnosticHud::handleInterfaceLeftButtonUp(const SDL_MouseButtonEvent&) {
    const std::string pressedButton = std::exchange(pressedButtonIdentifier_, {});
    const std::string pressedBanner = std::exchange(pressedBannerIdentifier_, {});
    const auto* hovered = context_->GetHoverElement();
    const auto* releasedButton = findOwningButton(hovered);
    const std::string releasedButtonIdentifier =
        (releasedButton != nullptr && !releasedButton->GetId().empty() && !isButtonDisabled(*releasedButton))
            ? releasedButton->GetId()
            : std::string{};
    const auto* releasedBanner = findDismissibleBanner(hovered);
    const std::string releasedBannerIdentifier =
        (releasedBanner != nullptr && releasedBanner->IsVisible(true)) ? releasedBanner->GetId() : std::string{};

    buttonCommandHandled_ = false;
    dispatchingMouseButtonUp_ = true;
    context_->ProcessMouseButtonUp(0, input::modifiers(SDL_GetModState()));
    dispatchingMouseButtonUp_ = false;

    if (!buttonCommandHandled_) {
        if (!pressedButton.empty() && pressedButton == releasedButtonIdentifier) {
            activate(pressedButton);
        } else if (!pressedBanner.empty() && pressedBanner == releasedBannerIdentifier) {
            dismissBanner(pressedBanner);
        }
    }
    if (std::exchange(pendingPointerRelease_, false) && context_ != nullptr) {
        releasePointer(*context_);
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

    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (isPointerOverPlanetCanvas(event.wheel.mouse_x, event.wheel.mouse_y)) {
            zoom(std::pow(1.16, static_cast<double>(amount)));
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
    } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const SDL_FPoint point{event.motion.x, event.motion.y};
        if (dragOrigin_) {
            if (!dragging_ && std::hypot(point.x - dragOrigin_->x, point.y - dragOrigin_->y) > 3.0f) {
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
            return;
        }
        movePointer(point.x, point.y);
    } else if (event.button.button == SDL_BUTTON_RIGHT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && !dragOrigin_) {
            movePointer(point.x, point.y);
            if (isPointerOverPlanetCanvas(point.x, point.y)) {
                document_->Focus();
                dragOrigin_ = lastPosition_ = point;
                dragButton_ = SDL_BUTTON_RIGHT;
                dragging_ = true;
            }
        } else if (event.type == SDL_EVENT_MOUSE_BUTTON_UP && dragOrigin_ && dragButton_ == SDL_BUTTON_RIGHT) {
            dragOrigin_.reset();
            dragButton_.reset();
            dragging_ = false;
            movePointer(point.x, point.y);
        }
    } else if (event.button.button == SDL_BUTTON_LEFT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            movePointer(point.x, point.y);
            if (!dragOrigin_ && isPointerOverPlanetCanvas(point.x, point.y)) {
                document_->Focus();
                dragOrigin_ = lastPosition_ = point;
                dragButton_ = SDL_BUTTON_LEFT;
                dragging_ = false;
            } else if (!dragOrigin_) {
                handleInterfaceLeftButtonDown(event.button);
            }
        } else if (dragOrigin_ && dragButton_ == SDL_BUTTON_LEFT) {
            const bool wasDragging = dragging_;
            dragOrigin_.reset();
            dragButton_.reset();
            dragging_ = false;
            movePointer(point.x, point.y);
            if (!wasDragging && isPointerOverPlanetCanvas(point.x, point.y)) {
                selectPlace(point.x, point.y);
            }
        } else if (!dragOrigin_) {
            movePointer(point.x, point.y);
            handleInterfaceLeftButtonUp(event.button);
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
        cancelPointerInteractions(true);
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
        cancelPointerInteractions(true);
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
