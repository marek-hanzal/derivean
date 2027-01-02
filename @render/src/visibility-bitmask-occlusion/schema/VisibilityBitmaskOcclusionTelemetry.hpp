#pragma once

#include <cstdint>

namespace derivean::render::visibilityBitmaskOcclusion {

// Lightweight per-frame telemetry snapshot for Visibility Bitmask AO & 1-Bounce Micro-Bounce.
struct VisibilityBitmaskOcclusionTelemetry {
    double visibilityBitmaskOcclusionPassMilliseconds = 0.0;
    bool visibilityBitmaskOcclusionEnabled = false;
    bool previousSceneColorReprojected = false;
    std::uint32_t textureAllocationCount = 0U;
};

} // namespace derivean::render::visibilityBitmaskOcclusion
