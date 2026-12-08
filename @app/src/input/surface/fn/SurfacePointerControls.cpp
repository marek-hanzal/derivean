#include "input/surface/fn/SurfacePointerControls.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::application::input {

namespace {

constexpr float kMouseLookSensitivityRadiansPerPixel = 0.0024f;
constexpr float kMaximumPitchRadians = 1.54f;

} // namespace

void applySurfacePointerLook(
    engine::camera::CameraState& camera,
    const DesktopInputState& inputState,
    const SDL_MouseMotionEvent& motion
) {
    const float zoomScale = inputState.zoomHeld ? 0.30f : 1.0f;
    camera.surfaceYawRadians +=
        motion.xrel * kMouseLookSensitivityRadiansPerPixel * zoomScale;
    camera.surfacePitchRadians = std::clamp(
        camera.surfacePitchRadians -
            motion.yrel * kMouseLookSensitivityRadiansPerPixel * zoomScale,
        -kMaximumPitchRadians,
        kMaximumPitchRadians
    );
}

void applySurfaceScroll(engine::camera::CameraState& camera, const SDL_MouseWheelEvent& wheel) {
    // On macOS, holding Shift while scrolling turns vertical wheel.y into horizontal wheel.x.
    const float wheelDelta =
        (std::abs(wheel.y) > 1.0e-5f) ? wheel.y : wheel.x;
    if (std::abs(wheelDelta) > 1.0e-5f) {
        const float clampedDelta = std::clamp(wheelDelta, -4.0f, 4.0f);
        const float speedMultiplier = std::pow(1.35f, clampedDelta);
        camera.surfaceMoveSpeedMetersPerSecond = std::clamp(
            camera.surfaceMoveSpeedMetersPerSecond * speedMultiplier,
            2.0f,
            25000.0f
        );
    }
}

} // namespace derivean::application::input
