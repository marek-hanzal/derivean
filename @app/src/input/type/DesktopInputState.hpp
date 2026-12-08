#pragma once

#include <optional>

namespace derivean::application::input {

// Transient desktop pointer/keyboard interaction state owned by the main event loop.
struct DesktopInputState {
    bool applicationRunning = true;
    bool globeLeftMouseDragging = false;
    bool surfaceLeftMouseDragging = false;
    bool jumpQueued = false;
    bool zoomHeld = false;
    float globeDragAccumulatedPixels = 0.0f;
    float pointerNormalizedX = 0.5f;
    float pointerNormalizedY = 0.5f;
    std::optional<double> lastSurfaceSpacePressTimestampSeconds;
};

} // namespace derivean::application::input
