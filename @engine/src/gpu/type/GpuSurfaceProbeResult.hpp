#pragma once

#include "gpu/type/GpuSurfaceProbeCollisionPayload.hpp"
#include "gpu/type/GpuSurfaceProbeLiquidPatch.hpp"

#include <memory>

namespace derivean::engine::gpu {

constexpr std::size_t kGpuSurfaceProbeGpuByteSize = sizeof(GpuSurfaceProbeCollisionPayload) + sizeof(GpuSurfaceProbeLiquidPatch);

struct GpuSurfaceProbeResult : GpuSurfaceProbeCollisionPayload {
    // CPU-side dispatch metadata binds crosshair hits to their exact ray and anchor.
    bool hasRayMetadata = false;
    // True for real GPU crosshair probes and synthetic CPU probes; false for origin-foot-only vertical nadir GPU probes (#112 P2).
    bool hasCrosshairRaySample = true;
    std::uint64_t probeAnchorGeneration = 0ULL;
    float probeRayOriginX = 0.0f;
    float probeRayOriginY = 0.0f;
    float probeRayOriginZ = 0.0f;
    float probeRayDirX = 0.0f;
    float probeRayDirY = 0.0f;
    float probeRayDirZ = -1.0f;
    // Domain 3 sub-cell shift remainder [m] active when this probe was dispatched (strictly in [-32, +32] m).
    // Centers the shared D3 exclusion / horizon clip box at (-domain3RemainderEastMeters, -domain3RemainderNorthMeters).
    float domain3RemainderEastMeters = 0.0f;
    float domain3RemainderNorthMeters = 0.0f;

    // Cached and copied with the probe. Its coordinates stay relative to the original probe center.
    std::shared_ptr<const GpuSurfaceProbeLiquidPatch> liquidContactPatch;
};

} // namespace derivean::engine::gpu
