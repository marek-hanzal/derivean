#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "player/contact/constant/LiquidContactThresholds.hpp"
#include "player/contact/type/CapsuleHeightSample.hpp"

namespace derivean::engine::player {

CapsuleHeightSample sampleCapsuleSolidPatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingThresholdY
) noexcept;

CapsuleHeightSample sampleCapsuleSurfacePatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float feetElevationMeters = kNoLiquidContactQuery
) noexcept;

} // namespace derivean::engine::player
