#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <glm/vec2.hpp>

namespace derivean::engine::player {

inline glm::vec2 computeFineCollisionPatchCenterMeters(const gpu::GpuSurfaceProbeResult& probe) noexcept {
    const glm::vec2 probeCenterMeters{probe.patchCenterEastMeters, probe.patchCenterNorthMeters};
    const auto* liquidPatch = probe.liquidContactPatch.get();
    if (liquidPatch == nullptr || liquidPatch->validFlag < 0.5f) {
        return probeCenterMeters;
    }

    // The fine patch occupies the middle of the liquid patch and inherits its anchor-relative phase.
    static_assert(gpu::kGpuSurfaceProbePatchSpacingMeters == gpu::gpuSurfaceDomainSpacingMeters[0U]);
    constexpr float liquidPatchHalfSpanMeters =
        0.5f * static_cast<float>(gpu::kGpuSurfaceProbeLiquidPatchDimension) * gpu::kGpuSurfaceProbePatchSpacingMeters;
    return probeCenterMeters + glm::vec2{
        liquidPatch->minimumRelativeEastMeters + liquidPatchHalfSpanMeters,
        liquidPatch->minimumRelativeNorthMeters + liquidPatchHalfSpanMeters,
    };
}

} // namespace derivean::engine::player
