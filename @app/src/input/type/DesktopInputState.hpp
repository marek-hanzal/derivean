#pragma once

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
    double lastSpacePressTimestampSeconds = -1.0e9;
};

} // namespace derivean::application::input
