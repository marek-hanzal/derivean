#include "input/flight/fn/FlightControls.hpp"
#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {
void DiagnosticHud::resetFlightInput() noexcept {
    flightMouse_.release();
    flightInput_ = {};
}

void DiagnosticHud::resumeFlight(std::uint64_t submittedNanoseconds) noexcept {
    // Keep held axes, but neither a queued release nor the next poll may charge time before this arrival.
    flightInput_.lastNanoseconds = submittedNanoseconds;
}

bool DiagnosticHud::acceptsFlightInput() const {
    return flightFocused_ && planet_ && planet_->flightActive() && !setupVisible_ && !helpVisible_ &&
           !input::editing(*context_);
}

void DiagnosticHud::applyFlightMotion(const engine::camera::FlightMotion& motion) {
    // Consume held-key time at the old eye. A held key can continue from the first submitted destination.
    if (motion.elapsedSeconds > 0 && planet_->surfaceFlight() && planet_->surfaceFlight()->source) {
        return;
    }
    const auto result = planet_->moveFlight(motion);
    if (!result) {
        resetFlightInput();
        feedback_ = result.error();
        updateFeedback();
    }
}

bool DiagnosticHud::advanceFlight(std::uint64_t nowNanoseconds) {
    if (!acceptsFlightInput()) {
        resetFlightInput();
        return false;
    }
    if (flightMouse_.captured() && !flightMouse_.looking()) {
        flightMouse_.release();
    }
    const auto motion = input::flightMovement(flightInput_, nowNanoseconds);
    if (motion.elapsedSeconds == 0) {
        return false;
    }
    applyFlightMotion(motion);
    return true;
}

bool DiagnosticHud::handleFlightEvent(const SDL_Event& event) {
    if (event.type == SDL_EVENT_WINDOW_FOCUS_LOST || event.type == SDL_EVENT_WINDOW_MINIMIZED ||
        event.type == SDL_EVENT_WINDOW_HIDDEN) {
        flightFocused_ = false;
        shiftHeld_ = false;
        resetFlightInput();
        return false;
    }
    if (event.type == SDL_EVENT_WINDOW_FOCUS_GAINED) {
        flightFocused_ = true;
    }
    if (event.type == SDL_EVENT_KEY_DOWN || event.type == SDL_EVENT_KEY_UP) {
        // SDL_GetModState already reflects the end of the queued batch, including any later Shift release.
        shiftHeld_ = flightFocused_ && (event.key.mod & SDL_KMOD_SHIFT);
    }
    if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_F && !event.key.repeat &&
        !(event.key.mod & (SDL_KMOD_GUI | SDL_KMOD_CTRL | SDL_KMOD_ALT)) && flightFocused_ && planet_ &&
        globeAvailable_ && !planet_->mapActive() && !planet_->localTerrainActive() && !setupVisible_ && !helpVisible_ &&
        !input::editing(*context_)) {
        const auto result = planet_->enterFlight();
        feedback_ = result ? "" : result.error();
        dragOrigin_.reset();
        document_->Focus();
        updateFeedback();
        return true;
    }
    if (!acceptsFlightInput()) {
        return false;
    }
    if (event.type == SDL_EVENT_KEY_DOWN || event.type == SDL_EVENT_KEY_UP) {
        auto next = flightInput_;
        if (!input::flightKey(next, event.key)) {
            return false;
        }
        // Only movement events settle a held interval. A map or modal opens against the last drawn pose.
        const auto movement = input::flightMovement(flightInput_, event.key.timestamp);
        next.lastNanoseconds = flightInput_.lastNanoseconds;
        flightInput_ = next;
        if (movement.elapsedSeconds > 0) {
            applyFlightMotion(movement);
        }
        return true;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_UP && event.button.button == SDL_BUTTON_RIGHT) {
        flightMouse_.release();
        return true;
    }
    if (event.type == SDL_EVENT_MOUSE_MOTION && flightMouse_.captured()) {
        (void)advanceFlight(event.motion.timestamp);
        if (flightMouse_.looking()) {
            applyFlightMotion(input::flightLook(event.motion, shiftHeld_));
        }
        return true;
    }
    const bool wheel = event.type == SDL_EVENT_MOUSE_WHEEL;
    const bool button = event.type == SDL_EVENT_MOUSE_BUTTON_DOWN || event.type == SDL_EVENT_MOUSE_BUTTON_UP;
    const bool target =
        event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && event.button.button == SDL_BUTTON_LEFT && shiftHeld_;
    if (flightMouse_.captured() && button && !(target && flightMouse_.looking())) {
        return true;
    }
    if (!wheel && !button) {
        return false;
    }
    const auto* displayed = planet_->presented();
    if (!displayed) {
        // The last stage under the pointer can still be the map or globe.
        return false;
    }
    if (!flightMouse_.captured()) {
        movePointer(wheel ? event.wheel.mouse_x : event.button.x, wheel ? event.wheel.mouse_y : event.button.y);
        const auto* hover = context_->GetHoverElement();
        if (!hover || hover->GetId() != "stage") {
            return false;
        }
        // The layout can already have expanded over the previously submitted inspector.
        if (target) {
            const auto& area = displayed->viewport;
            const auto column = event.button.x * displayed->pixelDensity - area.x;
            const auto row = event.button.y * displayed->pixelDensity - area.y;
            if (!(column >= 0 && row >= 0 && column < area.w && row < area.h)) {
                return true;
            }
        }
    }
    if (wheel) {
        (void)advanceFlight(event.wheel.timestamp);
        applyFlightMotion(input::flightSpeed(event.wheel));
        return true;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
        document_->Focus();
        if (target) {
            activate("flyToCrosshair");
        } else if (event.button.button == SDL_BUTTON_RIGHT && !flightMouse_.capture(event.button.windowID)) {
            feedback_ = SDL_GetError();
            updateFeedback();
        } else if (event.button.button == SDL_BUTTON_LEFT) {
            selectPlace(event.button.x, event.button.y);
        }
        return true;
    }
    return false;
}
} // namespace derivean::application::ui
