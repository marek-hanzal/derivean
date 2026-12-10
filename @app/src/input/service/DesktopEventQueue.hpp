#pragma once

#include <SDL3/SDL_events.h>
#include <SDL3/SDL_video.h>

namespace derivean::application::input {

class DesktopEventQueue final {
  public:
    DesktopEventQueue() = default;
    ~DesktopEventQueue();

    DesktopEventQueue(const DesktopEventQueue&) = delete;
    DesktopEventQueue& operator=(const DesktopEventQueue&) = delete;

    [[nodiscard]] bool initialize(SDL_Window* window) noexcept;
    [[nodiscard]] bool poll(SDL_Event& event) const noexcept;

  private:
    static bool SDLCALL preserveResize(void* context, SDL_Event* event) noexcept;

    Uint32 resizeEventType_ = 0;
    SDL_WindowID windowIdentifier_ = 0;
};

} // namespace derivean::application::input
