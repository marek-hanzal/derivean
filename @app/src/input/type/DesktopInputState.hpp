#pragma once

#include <cstdint>
#include <glm/vec2.hpp>
#include <optional>

namespace derivean::application::input {

// Transient desktop pointer/keyboard interaction state owned by the main event loop.
struct DesktopInputState {
    bool applicationRunning = true;
    bool globeLeftMouseDragging = false;
    bool pointerOutsideWindow = false;
    std::optional<glm::vec2> pointerPositionInWindow;
    std::uint64_t orbitalPointerGeneration = 0;
};

} // namespace derivean::application::input
