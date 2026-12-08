#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "player/contact/type/CapsuleHeightSample.hpp"

namespace derivean::engine::player {

CapsuleHeightSample sampleSweptCapsuleWaveHeightPatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float startEastMeters,
    float startNorthMeters,
    float endEastMeters,
    float endNorthMeters,
    float capsuleRadiusMeters,
    float solidClimbableThresholdY
) noexcept;

} // namespace derivean::engine::player
