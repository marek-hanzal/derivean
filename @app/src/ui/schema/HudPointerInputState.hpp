#pragma once

#include <SDL3/SDL_rect.h>
#include <SDL3/SDL_scancode.h>
#include <bitset>
#include <cstdint>
#include <optional>
#include <string>

namespace derivean::application::ui {

struct HudPointerInputState {
    bool surfaceLookCaptured = false;
    bool dragging = false;
    std::optional<std::uint8_t> dragButton;
    std::optional<SDL_FPoint> dragOrigin;
    std::uint8_t dragClickCount = 0U;
    SDL_FPoint lastPosition{};
    std::uint64_t lastCanvasClickNanoseconds = 0U;
    SDL_FPoint lastCanvasClickPosition{};
    std::string pressedButtonIdentifier;
    std::string pressedBannerIdentifier;
    bool buttonCommandHandled = false;
    bool dispatchingMouseButtonUp = false;
    bool pendingPointerRelease = false;
    std::bitset<SDL_SCANCODE_COUNT> heldKeys{};
    bool pendingSurfaceJump = false;
    std::uint64_t lastSurfaceSpaceNanoseconds = 0U;
};

} // namespace derivean::application::ui
