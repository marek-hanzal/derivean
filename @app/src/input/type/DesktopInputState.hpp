#pragma once

#include <cstdint>
#include <glm/vec2.hpp>
#include <optional>

namespace derivean::application::input {

// Transient desktop pointer/keyboard interaction state owned by the main event loop.
struct DesktopInputState {
    bool applicationRunning = true;
    bool globeLeftMouseDragging = false;
    bool surfaceLeftMouseDragging = false;
    bool jumpQueued = false;
    bool zoomHeld = false;
    bool pointerOutsideWindow = false;
    float globeDragAccumulatedPixels = 0.0f;
    std::optional<glm::vec2> pointerPositionInWindow;
    std::optional<glm::vec2> orbitalLandingPointer;
    std::uint64_t orbitalPointerGeneration = 0;
    std::optional<double> lastSurfaceSpacePressTimestampSeconds;
};

} // namespace derivean::application::input
