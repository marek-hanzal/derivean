#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "player/contact/type/CapsuleHeightSample.hpp"

namespace derivean::engine::player {

void sweepCapsuleHorizontal(
    const gpu::GpuSurfaceProbeResult& probe,
    float startEast,
    float startNorth,
    float& deltaEastMeters,
    float& deltaNorthMeters,
    float blockingHeightMeters,
    bool requireVerifiedCoverage,
    CapsuleHeightSample& finalSample
) noexcept;

} // namespace derivean::engine::player
