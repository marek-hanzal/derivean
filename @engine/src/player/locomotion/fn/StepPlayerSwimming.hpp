#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "player/locomotion/type/PlayerMovementFrame.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "player/type/PlayerLocomotionState.hpp"

namespace derivean::engine::player {

float stepPlayerSwimming(
    PlayerLocomotionState& locomotionState,
    const gpu::GpuSurfaceProbeResult& probe,
    const PlayerLocomotionCommand& command,
    const PlayerMovementFrame& frame,
    float gravity,
    float predictedLiquidSurfaceHeightMeters,
    float sweptSurfaceHeightMeters,
    float solidSupportHeightMeters
) noexcept;

} // namespace derivean::engine::player
