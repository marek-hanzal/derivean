#pragma once
#include <SDL3/SDL_rect.h>
#include <cstdint>

namespace derivean::application::ui {
[[nodiscard]] SDL_Rect planetViewport(std::uint32_t width, std::uint32_t height, float density, bool panelVisible,
                                      bool flight) noexcept;
} // namespace derivean::application::ui
