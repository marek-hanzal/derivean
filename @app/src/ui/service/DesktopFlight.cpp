#include "camera/fn/FlightMotion.hpp"
#include "input/flight/fn/FlightControls.hpp"
#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/map/fn/ReleasePointer.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {
void DiagnosticHud::resetFlightInput() noexcept {
    flightMouse_.release();
    flightInput_ = {};
    captureFailed_ = false;
}

void DiagnosticHud::resumeFlight(std::uint64_t submittedNanoseconds) noexcept {
    // Keep held axes, but neither a queued release nor the next poll may charge time before this arrival.
    flightInput_.lastNanoseconds = submittedNanoseconds;
}

bool DiagnosticHud::acceptsFlightInput() const {
    return flightWindow_ && flightFocused_ && planet_ && planet_->flightActive() && !planet_->inspectorVisible() &&
           !setupVisible_ && !helpVisible_ && !input::editing(*context_);
}

void DiagnosticHud::synchronizeFlightInput() {
    if (!acceptsFlightInput()) {
        resetFlightInput();
        return;
    }
    if (flightMouse_.looking()) {
        return;
    }
    if (flightMouse_.captured()) {
        // Retry a failed release before accepting another relative interval.
        flightMouse_.release();
        if (flightMouse_.captured()) {
            return;
        }
    }
    if (!flightMouse_.capture(flightWindow_)) {
        if (!captureFailed_) {
            std::fprintf(stderr, "[desktop] Could not capture the flight pointer: %s\n", SDL_GetError());
            captureFailed_ = true;
        }
        return;
    }
    captureFailed_ = false;
    captureNanoseconds_ = SDL_GetTicksNS();
}

void DiagnosticHud::applyFlightMotion(engine::camera::FlightMotion motion) {
    // Consume held-key time at the old eye. A held key can continue from the first submitted destination.
    if (motion.elapsedSeconds > 0) {
        if (planet_->surfaceFlight() && planet_->surfaceFlight()->source) {
            return;
        }
        if (shiftHeld_) {
            // Scale only the swept travel interval. Preserve the cruise setting, including at the speed limit.
            constexpr double boostedFlightMetersPerSecond = 75.0;
            constexpr double speedMultiplier =
                boostedFlightMetersPerSecond / engine::camera::playerFlightSpeedMetersPerSecond;
            if (const auto local = planet_->localTerrain(); local && local->flight) {
                motion.elapsedSeconds *= std::min(speedMultiplier, engine::camera::maximumFlightSpeedMetersPerSecond /
                                                                       local->flight->speedMetersPerSecond);
            }
        }
    }
    const auto result = planet_->moveFlight(motion);
    if (!result) {
        resetFlightInput();
        feedback_ = result.error();
        updateFeedback();
    }
}

bool DiagnosticHud::advanceFlight(std::uint64_t nowNanoseconds) {
    synchronizeFlightInput();
    if (!acceptsFlightInput()) {
        return false;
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
        return false;
    }
    if (event.type == SDL_EVENT_WINDOW_FOCUS_GAINED) {
        flightFocused_ = event.window.windowID == flightWindow_;
    }
    if (event.type == SDL_EVENT_KEY_DOWN || event.type == SDL_EVENT_KEY_UP) {
        // SDL_GetModState already reflects the end of the queued batch, including any later Shift release.
        const bool shift = flightFocused_ && (event.key.mod & SDL_KMOD_SHIFT);
        auto next = flightInput_;
        const bool movement = acceptsFlightInput() && input::flightKey(next, event.key);
        if (movement || (shift != shiftHeld_ && acceptsFlightInput() &&
                         (event.key.scancode == SDL_SCANCODE_LSHIFT || event.key.scancode == SDL_SCANCODE_RSHIFT))) {
            // Settle at the old speed before changing axes or Shift. Tab preserves the last submitted pose.
            const auto motion = input::flightMovement(flightInput_, event.key.timestamp);
            next.lastNanoseconds = flightInput_.lastNanoseconds;
            flightInput_ = next;
            if (motion.elapsedSeconds > 0) {
                applyFlightMotion(motion);
            }
        }
        shiftHeld_ = shift;
        if (movement) {
            return true;
        }
    }
    if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_F && !event.key.repeat &&
        !(event.key.mod & (SDL_KMOD_GUI | SDL_KMOD_CTRL | SDL_KMOD_ALT)) && flightFocused_ && planet_ &&
        globeAvailable_ && !planet_->mapActive() && !planet_->localTerrainActive() && !setupVisible_ && !helpVisible_ &&
        !input::editing(*context_)) {
        releasePointer(*context_);
        activate("enterFlight");
        synchronizeFlightInput();
        return true;
    }
    if (!acceptsFlightInput()) {
        return false;
    }
    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        // An absolute motion queued before focus or the return from a panel is not a camera delta.
        if (flightMouse_.looking() && event.motion.windowID == flightWindow_ &&
            event.motion.timestamp >= captureNanoseconds_ && (event.motion.xrel != 0 || event.motion.yrel != 0)) {
            (void)advanceFlight(event.motion.timestamp);
            if (flightMouse_.looking()) {
                applyFlightMotion(input::flightLook(event.motion));
            }
        }
        return true;
    }
    const bool wheel = event.type == SDL_EVENT_MOUSE_WHEEL;
    if (!wheel && event.type != SDL_EVENT_MOUSE_BUTTON_DOWN && event.type != SDL_EVENT_MOUSE_BUTTON_UP) {
        return false;
    }
    const auto* displayed = planet_->presented();
    if (!displayed || displayed->inspectorVisible || !displayed->localTerrain || !displayed->localTerrain->flight) {
        return true;
    }
    if (wheel) {
        (void)advanceFlight(event.wheel.timestamp);
        applyFlightMotion(input::flightSpeed(event.wheel));
    } else if (flightMouse_.looking() && event.type == SDL_EVENT_MOUSE_BUTTON_DOWN &&
               event.button.button == SDL_BUTTON_LEFT && shiftHeld_) {
        activate("flyToCrosshair");
    }
    return true;
}
} // namespace derivean::application::ui
