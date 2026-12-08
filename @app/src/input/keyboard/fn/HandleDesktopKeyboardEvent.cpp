#include "input/keyboard/fn/HandleDesktopKeyboardEvent.hpp"

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "input/orbit/fn/OrbitalPointerControls.hpp"
#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::input {

void handleDesktopKeyboardEvent(
    const SDL_KeyboardEvent& event,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState
) {
    if (event.type != SDL_EVENT_KEY_DOWN || event.repeat) {
        return;
    }
    const SDL_Keycode key = event.key;
    if (key == SDLK_SPACE || key == SDLK_0 || key == SDLK_P) {
        worldState.isSimulationPaused = !worldState.isSimulationPaused;
    } else if (key == SDLK_M) {
        worldState.cameraState.orbitalDiagnosticOverlayMode =
            engine::camera::cycleActiveOrbitalDiagnosticOverlayMode(
                worldState.cameraState.orbitalDiagnosticOverlayMode, (event.mod & SDL_KMOD_SHIFT) != 0
            );
    } else if (key == SDLK_PERIOD) {
        worldState.isSimulationPaused = true;
        ++worldState.pendingSingleStepCount;
    } else if (key == SDLK_R) {
        invalidateOrbitalPointerPicking(inputState);
        engine::world::resetSimulationWorld(worldState);
    } else if (key == SDLK_U) {
        worldState.cameraState.orbitalUnlitEnabled = !worldState.cameraState.orbitalUnlitEnabled;
    } else if (key == SDLK_F) {
        invalidateOrbitalPointerPicking(inputState);
        worldState.cameraState.orbitalFlatMapEnabled = !worldState.cameraState.orbitalFlatMapEnabled;
        if (!worldState.cameraState.orbitalFlatMapEnabled) {
            worldState.cameraState.orbitalFlatZoom = 1.0f;
            worldState.cameraState.orbitalFlatCenterLatRadians = 0.0f;
        }
    } else {
        for (const auto& preset : orbit::desktopTimeJumpPresets) {
            if (key == preset.shortcut) {
                engine::world::queueOrbitalTimeWarpDuration(worldState, preset.durationSeconds);
                break;
            }
        }
    }
}

} // namespace derivean::application::input
