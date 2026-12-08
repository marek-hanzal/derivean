#include "input/keyboard/fn/HandleDesktopKeyboardEvent.hpp"

#include "input/pointer/fn/ApplyViewModePointerCapture.hpp"
#include "input/surface/fn/ApplySurfaceKeyboardMovement.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "input/orbit/fn/OrbitalPointerControls.hpp"
#include "orbit/time/constant/DesktopWarpRatePresets.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>

namespace derivean::application::input {

namespace {

constexpr double kDoubleSpaceWindowSeconds = 0.280;

void toggleSurfaceLocomotionMode(
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState
) noexcept {
    worldState.cameraState.isWalkModeEnabled = !worldState.cameraState.isWalkModeEnabled;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    cancelSurfaceSpaceInput(inputState);
}

} // namespace

void handleDesktopKeyboardEvent(
    const SDL_KeyboardEvent& event,
    SDL_Window* mainWindow,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    double currentWallClockSeconds
) {
    if (event.type == SDL_EVENT_KEY_DOWN && !event.repeat) {
        const SDL_Keycode keyCode = event.key;
        const auto previousViewMode = worldState.activeViewMode;
        if (keyCode == SDLK_ESCAPE) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                invalidateOrbitalPointerPicking(inputState);
                engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
                applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
            } else if (SDL_GetWindowRelativeMouseMode(mainWindow)) {
                SDL_SetWindowRelativeMouseMode(mainWindow, false);
            } else {
                inputState.applicationRunning = false;
            }
        } else if (keyCode == SDLK_TAB) {
            invalidateOrbitalPointerPicking(inputState);
            inputState.globeLeftMouseDragging = false;
            const engine::camera::ViewMode nextMode =
                (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels)
                    ? engine::camera::ViewMode::OrbitalGlobe
                    : engine::camera::ViewMode::SurfaceVoxels;
            engine::world::switchActiveViewMode(worldState, nextMode);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_SPACE) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                worldState.isSimulationPaused = !worldState.isSimulationPaused;
            } else if (
                inputState.lastSurfaceSpacePressTimestampSeconds &&
                currentWallClockSeconds - *inputState.lastSurfaceSpacePressTimestampSeconds <= kDoubleSpaceWindowSeconds
            ) {
                toggleSurfaceLocomotionMode(worldState, inputState);
            } else {
                inputState.lastSurfaceSpacePressTimestampSeconds = currentWallClockSeconds;
                if (worldState.cameraState.isWalkModeEnabled) {
                    inputState.jumpQueued = true;
                }
            }
        } else if (keyCode == SDLK_Z) {
            inputState.zoomHeld = true;
        } else if (keyCode == SDLK_0 || keyCode == SDLK_P) {
            worldState.isSimulationPaused = !worldState.isSimulationPaused;
        } else if (keyCode == SDLK_1) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, orbit::secondsPerDay);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_2) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 10.0 * orbit::secondsPerDay);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_3) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 100.0 * orbit::secondsPerDay);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_4) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, orbit::secondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_5) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 10.0 * orbit::secondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_6) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 100.0 * orbit::secondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_7) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 1000.0 * orbit::secondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_8) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 100000.0 * orbit::secondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_9) {
            engine::world::queueOrbitalTimeWarpDuration(worldState, 1000000.0 * orbit::secondsPerJulianYear);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_LEFTBRACKET || keyCode == SDLK_RIGHTBRACKET) {
            const auto& warpPresets = orbit::desktopWarpRatePresets;
            const int presetCount = static_cast<int>(warpPresets.size());
            int currentPresetIndex = 0;
            for (int presetIndex = 0; presetIndex < presetCount; ++presetIndex) {
                if (worldState.orbitalWarpRateSecondsPerRealSecond >=
                    warpPresets[presetIndex].rateSecondsPerRealSecond - 1.0) {
                    currentPresetIndex = presetIndex;
                }
            }
            const int nextPresetIndex =
                std::clamp(currentPresetIndex + ((keyCode == SDLK_RIGHTBRACKET) ? 1 : -1), 0, presetCount - 1);
            engine::world::setOrbitalWarpRate(worldState, warpPresets[nextPresetIndex].rateSecondsPerRealSecond);
            applyViewModePointerCapture(mainWindow, worldState.activeViewMode);
        } else if (keyCode == SDLK_M) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                const bool reverseCycle = (event.mod & SDL_KMOD_SHIFT) != 0;
                worldState.cameraState.orbitalDiagnosticOverlayMode =
                    engine::camera::cycleActiveOrbitalDiagnosticOverlayMode(
                        worldState.cameraState.orbitalDiagnosticOverlayMode,
                        reverseCycle
                    );
            }
        } else if (keyCode == SDLK_PERIOD) {
            worldState.isSimulationPaused = true;
            worldState.pendingSingleStepCount += 1U;
        } else if (keyCode == SDLK_R) {
            invalidateOrbitalPointerPicking(inputState);
            engine::world::resetSimulationWorld(worldState);
        } else if (keyCode == SDLK_U) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                worldState.cameraState.orbitalUnlitEnabled = !worldState.cameraState.orbitalUnlitEnabled;
            }
        } else if (keyCode == SDLK_F) {
            if (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe) {
                invalidateOrbitalPointerPicking(inputState);
                worldState.cameraState.orbitalFlatMapEnabled = !worldState.cameraState.orbitalFlatMapEnabled;
                if (!worldState.cameraState.orbitalFlatMapEnabled) {
                    worldState.cameraState.orbitalFlatZoom = 1.0f;
                    worldState.cameraState.orbitalFlatCenterLatRadians = 0.0f;
                }
            } else {
                toggleSurfaceLocomotionMode(worldState, inputState);
            }
        }
        // A departure and return can both be handled before the next movement update.
        if (worldState.activeViewMode != previousViewMode) {
            cancelSurfaceSpaceInput(inputState);
        }
        return;
    }

    if (event.type == SDL_EVENT_KEY_UP) {
        if (event.key == SDLK_Z) {
            inputState.zoomHeld = false;
        }
        return;
    }
}

} // namespace derivean::application::input
