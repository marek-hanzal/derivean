#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "player/contact/constant/LiquidContactThresholds.hpp"
#include "player/contact/type/CapsuleHeightSample.hpp"

namespace derivean::engine::player {

void refineCapsuleLiquidContact(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    CapsuleHeightSample& surface,
    float feetElevationMeters = kNoLiquidContactQuery
) noexcept;

} // namespace derivean::engine::player
