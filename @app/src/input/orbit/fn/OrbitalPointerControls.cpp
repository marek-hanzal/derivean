#include "input/orbit/fn/OrbitalPointerControls.hpp"

#include "input/pointer/fn/ApplyViewModePointerCapture.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::application::input {

void invalidateOrbitalPointerPicking(DesktopInputState& inputState) noexcept {
    inputState.orbitalLandingPointer.reset();
    ++inputState.orbitalPointerGeneration;
}

void constrainFlatMapLatitude(engine::camera::CameraState& camera, float viewportAspectRatio) noexcept {
    const auto projectionScale = engine::globe::computeOrbitalFlatMapScale(viewportAspectRatio, camera.orbitalFlatZoom);
    camera.orbitalFlatCenterLatRadians = engine::globe::clampOrbitalFlatMapCenterLatitude(
        camera.orbitalFlatCenterLatRadians, projectionScale.y
    );
}

void applyOrbitalLandingClick(
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    SDL_Window* mainWindow,
    float normalizedX,
    float normalizedY,
    float aspectRatio
) {
    if (worldState.cameraState.orbitalFlatMapEnabled) {
        const auto globeHit = engine::globe::raycastOrbitalFlatMap(
            normalizedX,
            normalizedY,
            aspectRatio,
            worldState.cameraState.orbitalFlatCenterLonRadians,
            worldState.cameraState.orbitalFlatCenterLatRadians,
            worldState.cameraState.orbitalFlatZoom
        );
        if (globeHit.hasValidHit) {
            engine::world::landAtPlanetDirection(worldState, globeHit.unitDirection);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        }
    } else if (normalizedX >= 0.0f && normalizedX < 1.0f && normalizedY >= 0.0f && normalizedY < 1.0f) {
        inputState.orbitalLandingPointer = glm::vec2{normalizedX, normalizedY};
    }
}

void applyOrbitalPointerDrag(
    engine::camera::CameraState& camera,
    DesktopInputState& inputState,
    const SDL_MouseMotionEvent& motion,
    float windowWidth,
    float windowHeight,
    float aspectRatio
) {
    inputState.globeDragAccumulatedPixels += std::hypot(motion.xrel, motion.yrel);
    if (camera.orbitalFlatMapEnabled) {
        constexpr float halfTurnRadians = std::numbers::pi_v<float>;
        const glm::vec2 projectionScale = engine::globe::computeOrbitalFlatMapScale(
            aspectRatio,
            camera.orbitalFlatZoom
        );
        const float horizontalMotion = 2.0f * motion.xrel / windowWidth;
        const float verticalMotion = -2.0f * motion.yrel / windowHeight;
        const float longitudeMotionRadians =
            (horizontalMotion / std::max(projectionScale.x, 1.0e-5f)) * halfTurnRadians;
        const float latitudeMotionRadians =
            (verticalMotion / std::max(projectionScale.y, 1.0e-5f)) * (halfTurnRadians * 0.5f);
        camera.orbitalFlatCenterLonRadians = std::remainder(
            camera.orbitalFlatCenterLonRadians - longitudeMotionRadians,
            2.0f * halfTurnRadians
        );
        camera.orbitalFlatCenterLatRadians = engine::globe::clampOrbitalFlatMapCenterLatitude(
            camera.orbitalFlatCenterLatRadians - latitudeMotionRadians, projectionScale.y
        );
    } else {
        const float altitudeRatio = std::max(
            0.08f,
            (camera.orbitalDistanceUnits - engine::globe::orbitalGlobeRenderRadius) /
                engine::globe::orbitalGlobeRenderRadius
        );
        const float dragRadiansPerPixel =
            (2.0f * altitudeRatio * std::tan(0.5f * camera.verticalFieldOfViewRadians)) /
            windowHeight;
        const float orbitScale = dragRadiansPerPixel * 0.85f;
        camera.orbitalAzimuthRadians += motion.xrel * orbitScale;
        camera.orbitalElevationRadians = std::clamp(
            camera.orbitalElevationRadians + motion.yrel * orbitScale,
            -1.48f,
            1.48f
        );
    }
}

void applyOrbitalScroll(engine::camera::CameraState& camera, float wheelDelta, float aspectRatio) {
    if (camera.orbitalFlatMapEnabled) {
        camera.orbitalFlatZoom = std::clamp(
            camera.orbitalFlatZoom * std::pow(1.12f, wheelDelta),
            1.0f,
            8.0f
        );
        constrainFlatMapLatitude(camera, aspectRatio);
    } else {
        camera.orbitalDistanceUnits = std::clamp(
            camera.orbitalDistanceUnits * std::pow(0.90f, wheelDelta),
            11.8f,
            65.0f
        );
    }
}

} // namespace derivean::application::input
