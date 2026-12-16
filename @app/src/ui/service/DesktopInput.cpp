// Cohesive DiagnosticHud pointer & SDL event dispatcher (~255 lines): owns RmlUi button click tracking,
// natural grab-and-drag orbital/2:1-map pan/zoom, double-click landing/teleport, and scancode state tracking.
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet-view/fn/PlanetView.hpp"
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
    dragClickCount_ = 0U;
    dragging_ = false;
    lastCanvasClickNanoseconds_ = 0U;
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
    return globeAvailable_ && !setupVisible_ && !helpVisible_ && !homeMenuVisible_ &&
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
    if (surfaceModeActive_ && !surfaceMapOverlayOpen_ && !setupVisible_ && !helpVisible_ && !homeMenuVisible_) {
        handleSurfacePointer(event);
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (isPointerOverPlanetCanvas(event.wheel.mouse_x, event.wheel.mouse_y)) {
            const double zoomBase = (planet_ && planet_->isFlatMapActive()) ? 1.12 : 1.16;
            zoom(std::pow(zoomBase, static_cast<double>(amount)));
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
    } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const SDL_FPoint point{event.motion.x, event.motion.y};
        if (dragOrigin_) {
            if (!dragging_ && std::hypot(point.x - dragOrigin_->x, point.y - dragOrigin_->y) > 3.0f) {
                dragging_ = true;
                lastCanvasClickNanoseconds_ = 0U;
            }
            if (dragging_) {
                const double deltaHorizontalPixels =
                    static_cast<double>(point.x - lastPosition_.x) * static_cast<double>(displayDensityScale_);
                const double deltaVerticalPixels =
                    static_cast<double>(point.y - lastPosition_.y) * static_cast<double>(displayDensityScale_);
                if (planet_ && planet_->isFlatMapActive()) {
                    if (auto outcome = planet_->panFlatMapPixels(deltaHorizontalPixels, deltaVerticalPixels);
                        !outcome) {
                        setFeedback(outcome.error());
                    }
                } else {
                    const auto viewport = planetViewport();
                    double radiansPerPixel =
                        std::numbers::pi / static_cast<double>(std::max(1, std::min(viewport.w, viewport.h)));
                    if (planet_) {
                        const auto cameraState = engine::planetView::toCameraState(planet_->view());
                        radiansPerPixel = engine::camera::computeOrbitalGlobeDragRadiansPerPixel(
                            cameraState.orbitalDistanceUnits, cameraState.verticalFieldOfViewRadians, viewport.w,
                            viewport.h);
                    }
                    rotate(deltaHorizontalPixels * radiansPerPixel, deltaVerticalPixels * radiansPerPixel);
                }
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
                lastCanvasClickNanoseconds_ = 0U;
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
                dragClickCount_ = event.button.clicks;
                dragging_ = false;
            } else if (!dragOrigin_) {
                lastCanvasClickNanoseconds_ = 0U;
                handleInterfaceLeftButtonDown(event.button);
            }
        } else if (dragOrigin_ && dragButton_ == SDL_BUTTON_LEFT) {
            const bool wasDragging = dragging_;
            const std::uint8_t recordedClicks = std::exchange(dragClickCount_, 0U);
            dragOrigin_.reset();
            dragButton_.reset();
            dragging_ = false;
            movePointer(point.x, point.y);
            if (!wasDragging && isPointerOverPlanetCanvas(point.x, point.y)) {
                constexpr std::uint64_t doubleClickWindowNanoseconds = 350'000'000U;
                const std::uint64_t now = event.button.timestamp == 0U ? SDL_GetTicksNS() : event.button.timestamp;
                const bool quickSecondClick =
                    lastCanvasClickNanoseconds_ > 0U && now >= lastCanvasClickNanoseconds_ &&
                    (now - lastCanvasClickNanoseconds_) <= doubleClickWindowNanoseconds &&
                    std::hypot(point.x - lastCanvasClickPosition_.x, point.y - lastCanvasClickPosition_.y) <= 8.0f;
                const bool isDoubleClick = (event.button.clicks >= 2U) || (recordedClicks >= 2U) || quickSecondClick;
                if (isDoubleClick) {
                    lastCanvasClickNanoseconds_ = 0U;
                    landOrTeleportAtPlace(point.x, point.y);
                } else {
                    lastCanvasClickNanoseconds_ = now;
                    lastCanvasClickPosition_ = point;
                    selectPlace(point.x, point.y);
                }
            }
        } else if (!dragOrigin_) {
            movePointer(point.x, point.y);
            handleInterfaceLeftButtonUp(event.button);
        }
    }
}

void DiagnosticHud::handleEvent(const SDL_Event& event) {
    if (event.type == SDL_EVENT_KEY_DOWN || event.type == SDL_EVENT_KEY_UP) {
        const SDL_Scancode scancode = event.key.scancode != SDL_SCANCODE_UNKNOWN
                                          ? event.key.scancode
                                          : SDL_GetScancodeFromKey(event.key.key, nullptr);
        if (scancode > SDL_SCANCODE_UNKNOWN && scancode < SDL_SCANCODE_COUNT) {
            heldKeys_.set(static_cast<std::size_t>(scancode), event.type == SDL_EVENT_KEY_DOWN);
        }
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
