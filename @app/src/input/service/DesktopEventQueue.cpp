#include "input/service/DesktopEventQueue.hpp"

#include <SDL3/SDL_error.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstring>

namespace derivean::application::input {
namespace {

// SDL queues the entire SDL_Event. Keep the two size fields after the user-event header
// so the queued event carries its own payload without borrowed storage or an allocation.
constexpr std::size_t resizePayloadOffset = sizeof(SDL_UserEvent);
static_assert(resizePayloadOffset + sizeof(SDL_Point) <= sizeof(SDL_Event));
static_assert(offsetof(SDL_WindowEvent, windowID) == offsetof(SDL_UserEvent, windowID));

} // namespace

DesktopEventQueue::~DesktopEventQueue() {
    if (resizeEventType_ != 0) {
        SDL_SetEventFilter(nullptr, nullptr);
        SDL_FlushEvent(resizeEventType_);
    }
}

bool DesktopEventQueue::initialize(SDL_Window* window) noexcept {
    if (SDL_GetEventFilter(nullptr, nullptr)) {
        return SDL_SetError("The desktop event queue requires ownership of the SDL event filter");
    }
    windowIdentifier_ = SDL_GetWindowID(window);
    if (windowIdentifier_ == 0) {
        return false;
    }
    resizeEventType_ = SDL_RegisterEvents(1);
    if (resizeEventType_ == 0) {
        return SDL_SetError("Could not register the desktop resize event");
    }
    SDL_SetEventFilter(preserveResize, this);
    return true;
}

bool SDLCALL DesktopEventQueue::preserveResize(void* context, SDL_Event* event) noexcept {
    const auto& queue = *static_cast<const DesktopEventQueue*>(context);
    if ((event->type == SDL_EVENT_WINDOW_RESIZED || event->type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED) &&
        event->window.windowID == queue.windowIdentifier_) {
        // SDL 3.4.22 coalesces native sizes by type and window ID before pushing them.
        // Store these sizes under a private type until polling. SDL's native window observers
        // have already received the resize. See the SDL event sources in docs/credits.md.
        const SDL_Point size{event->window.data1, event->window.data2};
        SDL_Event resize{};
        resize.user.type = queue.resizeEventType_;
        resize.user.timestamp = event->window.timestamp;
        resize.user.windowID = event->window.windowID;
        resize.user.code = static_cast<Sint32>(event->type);
        std::memcpy(reinterpret_cast<std::byte*>(&resize) + resizePayloadOffset, &size, sizeof(size));
        *event = resize;
    }
    return true;
}

bool DesktopEventQueue::poll(SDL_Event& event) const noexcept {
    if (!SDL_PollEvent(&event)) {
        return false;
    }
    if (event.type == resizeEventType_) {
        SDL_Point size{};
        std::memcpy(&size, reinterpret_cast<const std::byte*>(&event) + resizePayloadOffset, sizeof(size));
        event.window = SDL_WindowEvent{
            .type = static_cast<SDL_EventType>(event.user.code),
            .reserved = 0,
            .timestamp = event.user.timestamp,
            .windowID = event.user.windowID,
            .data1 = size.x,
            .data2 = size.y,
        };
    }
    return true;
}

} // namespace derivean::application::input
