#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::test {

// Fast (<1 ms) geometry, raycast, ENU, antimeridian/dateline, and default-spawn preservation checks for #138.
bool verifyLongitudeSignFastContracts138(
    const engine::world::SimulationWorldState& initialDefaultWorld
);

// Full end-to-end #138 contract: runs the fast geometry/raycast/ENU/dateline/spawn checks plus
// live GPU landing transition and RmlUi DiagnosticHud coordinate verification.
bool verifyLongitudeSignConsistency138(
    const render::device::GraphicsDevice& graphicsDevice
);

} // namespace derivean::application::test
