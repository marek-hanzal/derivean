#pragma once
#include <SDL3/SDL_video.h>

namespace derivean::application::input {
// Release relative mode before transferring control to the interface or destroying the desktop.
class FlightMouse final {
  public:
    FlightMouse() = default;
    FlightMouse(const FlightMouse&) = delete;
    FlightMouse& operator=(const FlightMouse&) = delete;
    ~FlightMouse();

    [[nodiscard]] bool capture(SDL_WindowID window);
    [[nodiscard]] bool captured() const noexcept;
    void release() noexcept;

  private:
    SDL_Window* window_ = nullptr;
};
} // namespace derivean::application::input
