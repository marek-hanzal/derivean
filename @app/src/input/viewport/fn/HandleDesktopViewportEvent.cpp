#include "input/viewport/fn/HandleDesktopViewportEvent.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "input/orbit/fn/OrbitalPointerControls.hpp"

#include <algorithm>

namespace derivean::application::input {

std::optional<DesktopViewport> readDesktopViewport(SDL_Window* window) noexcept {
    int windowWidth = 0;
    int windowHeight = 0;
    int pixelWidth = 0;
    int pixelHeight = 0;
    if (!SDL_GetWindowSize(window, &windowWidth, &windowHeight) ||
        !SDL_GetWindowSizeInPixels(window, &pixelWidth, &pixelHeight)) {
        return std::nullopt;
    }
    if (std::min({windowWidth, windowHeight, pixelWidth, pixelHeight}) <= 0) {
        SDL_SetError("Window or drawable size is empty");
        return std::nullopt;
    }
    return DesktopViewport{
        windowWidth, windowHeight,
        static_cast<std::uint32_t>(pixelWidth), static_cast<std::uint32_t>(pixelHeight),
    };
}

float computeWindowPixelDensity(const DesktopViewport& viewport) noexcept {
    return static_cast<float>(viewport.pixelWidth) / static_cast<float>(viewport.windowWidth);
}

float computeDrawableAspectRatio(std::uint32_t pixelWidth, std::uint32_t pixelHeight) noexcept {
    return static_cast<float>(pixelWidth) / static_cast<float>(std::max(pixelHeight, 1U));
}


glm::vec2 computeNormalizedDesktopPointerPosition(
    const DesktopInputState& inputState, const DesktopViewport& viewport
) noexcept {
    if (inputState.pointerOutsideWindow) {
        return glm::vec2{-1.0f, -1.0f};
    }
    if (!inputState.pointerPositionInWindow) {
        return glm::vec2{0.5f, 0.5f};
    }
    return *inputState.pointerPositionInWindow /
        glm::vec2{static_cast<float>(viewport.windowWidth), static_cast<float>(viewport.windowHeight)};
}


void handleDesktopViewportEvent(
    const SDL_WindowEvent& event,
    SDL_Window* mainWindow,
    ui::DiagnosticHud& diagnosticOverlay,
    engine::camera::CameraState& camera,
    DesktopInputState& inputState,
    DesktopViewport& viewport
) {
    const bool windowSizeChanged = event.type == SDL_EVENT_WINDOW_RESIZED;
    const bool pixelSizeChanged = event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED;
    const bool displayScaleChanged = event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED;
    if (event.windowID != SDL_GetWindowID(mainWindow)) {
        return;
    }
    const DesktopViewport previousViewport = viewport;
    if (windowSizeChanged || pixelSizeChanged) {
        if (event.data1 <= 0 || event.data2 <= 0) {
            return;
        }
        if (windowSizeChanged) {
            viewport.windowWidth = event.data1;
            viewport.windowHeight = event.data2;
        } else {
            viewport.pixelWidth = static_cast<std::uint32_t>(event.data1);
            viewport.pixelHeight = static_cast<std::uint32_t>(event.data2);
        }
    }
    if (displayScaleChanged ||
        viewport.windowWidth != previousViewport.windowWidth || viewport.windowHeight != previousViewport.windowHeight ||
        viewport.pixelWidth != previousViewport.pixelWidth || viewport.pixelHeight != previousViewport.pixelHeight) {
        invalidateOrbitalPointerPicking(inputState);
    }
    if ((pixelSizeChanged || displayScaleChanged) && camera.orbitalFlatMapEnabled) {
        constrainFlatMapLatitude(
            camera, computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight)
        );
    }
    diagnosticOverlay.resizeViewport(
        viewport.pixelWidth, viewport.pixelHeight, computeWindowPixelDensity(viewport)
    );
}

} // namespace derivean::application::input
