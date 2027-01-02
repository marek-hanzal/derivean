#pragma once

#include <SDL3/SDL_events.h>

namespace derivean::application {

// Summarizes drained SDL window and input events so the desktop frame pacer reacts immediately to user interaction,
// monitor moves (ProMotion / VRR display changes), and window focus/occlusion transitions.
struct DesktopEventDrainSummary {
    bool handledAnyEvent = false;
    bool receivedInteractiveInput = false;
    bool displayChanged = false;
    bool windowAttentionChanged = false;
};

[[nodiscard]] constexpr bool isInteractiveWakeEvent(SDL_EventType eventType) noexcept {
    switch (eventType) {
    case SDL_EVENT_MOUSE_MOTION:
    case SDL_EVENT_MOUSE_BUTTON_DOWN:
    case SDL_EVENT_MOUSE_BUTTON_UP:
    case SDL_EVENT_MOUSE_WHEEL:
    case SDL_EVENT_KEY_DOWN:
    case SDL_EVENT_KEY_UP:
    case SDL_EVENT_TEXT_INPUT:
        return true;
    default:
        return false;
    }
}

[[nodiscard]] constexpr bool isDisplayRefreshChangeEvent(SDL_EventType eventType) noexcept {
    switch (eventType) {
    case SDL_EVENT_WINDOW_DISPLAY_CHANGED:
    case SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED:
    case SDL_EVENT_WINDOW_ICCPROF_CHANGED:
    case SDL_EVENT_WINDOW_HDR_STATE_CHANGED:
    case SDL_EVENT_WINDOW_ENTER_FULLSCREEN:
    case SDL_EVENT_WINDOW_LEAVE_FULLSCREEN:
        return true;
    default:
        return false;
    }
}

[[nodiscard]] constexpr bool isWindowAttentionChangeEvent(SDL_EventType eventType) noexcept {
    switch (eventType) {
    case SDL_EVENT_WINDOW_FOCUS_GAINED:
    case SDL_EVENT_WINDOW_FOCUS_LOST:
    case SDL_EVENT_WINDOW_OCCLUDED:
    case SDL_EVENT_WINDOW_EXPOSED:
    case SDL_EVENT_WINDOW_MINIMIZED:
    case SDL_EVENT_WINDOW_RESTORED:
    case SDL_EVENT_WINDOW_HIDDEN:
    case SDL_EVENT_WINDOW_SHOWN:
        return true;
    default:
        return false;
    }
}

template <typename Queue, typename Desktop>
[[nodiscard]] DesktopEventDrainSummary drainDesktopEvents(Queue& events, Desktop& desktop) {
    DesktopEventDrainSummary summary{};
    SDL_Event event{};
    while (desktop.running() && events.poll(event)) {
        const auto eventType = static_cast<SDL_EventType>(event.type);
        if (isInteractiveWakeEvent(eventType)) {
            summary.receivedInteractiveInput = true;
        }
        if (isDisplayRefreshChangeEvent(eventType)) {
            summary.displayChanged = true;
        }
        if (isWindowAttentionChangeEvent(eventType)) {
            summary.windowAttentionChanged = true;
        }
        desktop.handleEvent(event);
        summary.handledAnyEvent = true;
    }
    return summary;
}

template <typename Queue, typename Desktop> [[nodiscard]] bool handleDesktopEvents(Queue& events, Desktop& desktop) {
    return drainDesktopEvents(events, desktop).handledAnyEvent;
}

} // namespace derivean::application
