#pragma once
#include <SDL3/SDL_mouse.h>
#include <SDL3/SDL_video.h>

namespace derivean::application::input {
// Release relative mode before transferring control to the interface or destroying the desktop.
class FlightMouse final {
  public:
    using RelativeMode = decltype(&SDL_SetWindowRelativeMouseMode);

    explicit FlightMouse(RelativeMode setRelativeMode = SDL_SetWindowRelativeMouseMode) noexcept
        : setRelativeMode_(setRelativeMode) {
    }

    FlightMouse(const FlightMouse&) = delete;
    FlightMouse& operator=(const FlightMouse&) = delete;
    ~FlightMouse();

    [[nodiscard]] bool capture(SDL_WindowID window);
    [[nodiscard]] bool captured() const noexcept;
    [[nodiscard]] bool looking() const noexcept;
    void release() noexcept;

  private:
    RelativeMode setRelativeMode_;
    SDL_Window* window_ = nullptr;
    bool releasePending_ = false;
};
} // namespace derivean::application::input
