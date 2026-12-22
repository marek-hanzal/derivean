#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/fn/HitTesting.hpp"
#include "ui/fn/ReleasePointer.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <cmath>
#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::cancelPointerInteractions(bool releaseContextPointer) {
    pointerInput_.dragOrigin.reset();
    pointerInput_.dragButton.reset();
    pointerInput_.dragClickCount = 0U;
    pointerInput_.dragging = false;
    pointerInput_.lastCanvasClickNanoseconds = 0U;
    pointerInput_.pressedButtonIdentifier.clear();
    pointerInput_.pressedBannerIdentifier.clear();
    if (!releaseContextPointer || context_ == nullptr) {
        return;
    }
    if (pointerInput_.dispatchingMouseButtonUp) {
        pointerInput_.pendingPointerRelease = true;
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
    return panelVisibility_.globeAvailable && !panelVisibility_.setupVisible && !panelVisibility_.helpVisible &&
           !panelVisibility_.homeMenuVisible &&
           isPointInViewport(planetViewport(), horizontal, vertical, displayDensityScale_) &&
           !isOverInteractiveControl(context_->GetHoverElement());
}

void DiagnosticHud::handleInterfaceLeftButtonDown(const SDL_MouseButtonEvent& button) {
    const auto* hovered = context_->GetHoverElement();
    const auto* owningButton = findOwningButton(hovered);
    pointerInput_.pressedButtonIdentifier.clear();
    pointerInput_.pressedBannerIdentifier.clear();
    if (button.clicks > 1 && owningButton != nullptr && owningButton->IsClassSet("single")) {
        return;
    }
    if (owningButton != nullptr && !owningButton->GetId().empty() && !isButtonDisabled(*owningButton)) {
        pointerInput_.pressedButtonIdentifier = owningButton->GetId();
    } else if (const auto* banner = findDismissibleBanner(hovered); banner != nullptr && banner->IsVisible(true)) {
        pointerInput_.pressedBannerIdentifier = banner->GetId();
    }
    context_->ProcessMouseButtonDown(0, input::modifiers(SDL_GetModState()));
}

void DiagnosticHud::handleInterfaceLeftButtonUp(const SDL_MouseButtonEvent&) {
    const std::string pressedButton = std::exchange(pointerInput_.pressedButtonIdentifier, {});
    const std::string pressedBanner = std::exchange(pointerInput_.pressedBannerIdentifier, {});
    const auto* hovered = context_->GetHoverElement();
    const auto* releasedButton = findOwningButton(hovered);
    const std::string releasedButtonIdentifier =
        (releasedButton != nullptr && !releasedButton->GetId().empty() && !isButtonDisabled(*releasedButton))
            ? releasedButton->GetId()
            : std::string{};
    const auto* releasedBanner = findDismissibleBanner(hovered);
    const std::string releasedBannerIdentifier =
        (releasedBanner != nullptr && releasedBanner->IsVisible(true)) ? releasedBanner->GetId() : std::string{};

    pointerInput_.buttonCommandHandled = false;
    pointerInput_.dispatchingMouseButtonUp = true;
    context_->ProcessMouseButtonUp(0, input::modifiers(SDL_GetModState()));
    pointerInput_.dispatchingMouseButtonUp = false;

    if (!pointerInput_.buttonCommandHandled) {
        if (!pressedButton.empty() && pressedButton == releasedButtonIdentifier) {
            activate(pressedButton);
        } else if (!pressedBanner.empty() && pressedBanner == releasedBannerIdentifier) {
            dismissBanner(pressedBanner);
        }
    }
    if (std::exchange(pointerInput_.pendingPointerRelease, false) && context_ != nullptr) {
        releasePointer(*context_);
    }
}

void DiagnosticHud::handleEvent(const SDL_Event& event) {
    if (event.type == SDL_EVENT_KEY_DOWN || event.type == SDL_EVENT_KEY_UP) {
        const SDL_Scancode scancode = event.key.scancode != SDL_SCANCODE_UNKNOWN
                                          ? event.key.scancode
                                          : SDL_GetScancodeFromKey(event.key.key, nullptr);
        if (scancode > SDL_SCANCODE_UNKNOWN && scancode < SDL_SCANCODE_COUNT) {
            pointerInput_.heldKeys.set(static_cast<std::size_t>(scancode), event.type == SDL_EVENT_KEY_DOWN);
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
        if (context_ && !pointerInput_.surfaceLookCaptured) {
            context_->ProcessMouseLeave();
        }
        break;
    case SDL_EVENT_WINDOW_FOCUS_LOST:
    case SDL_EVENT_WINDOW_MINIMIZED:
    case SDL_EVENT_WINDOW_HIDDEN:
        cancelPointerInteractions(true);
        pointerInput_.heldKeys.reset();
        pointerInput_.pendingSurfaceJump = false;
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
