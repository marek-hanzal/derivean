#pragma once

#include <SDL3/SDL_events.h>

namespace derivean::application {
template <typename Queue, typename Desktop> [[nodiscard]] bool handleDesktopEvents(Queue& events, Desktop& desktop) {
    bool handled = false;
    SDL_Event event{};
    while (desktop.running() && events.poll(event)) {
        desktop.handleEvent(event);
        handled = true;
    }
    return handled;
}
} // namespace derivean::application
