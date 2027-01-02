#pragma once

#include <cstdint>

namespace derivean::render::virtualShadowMaps {

// Live per-frame occupancy, cache efficiency, and timing telemetry for Clipmap Virtual Shadow Maps.
struct VirtualShadowMapTelemetry {
    std::uint32_t requestedPageCount = 0U;
    std::uint32_t cachedHitPageCount = 0U;
    std::uint32_t renderedDirtyPageCount = 0U;
    std::uint32_t allocatedPhysicalPages = 0U;
    std::uint32_t evictedPhysicalPages = 0U;
    std::uint32_t pendingBudgetDeferredPages = 0U;
    double pageCacheHitRate = 0.0;
    double virtualShadowMapPassMilliseconds = 0.0;
    std::uint32_t activeLightSelector = 0U;
    std::uint64_t fullInvalidationCount = 0U;
    std::uint64_t regionalInvalidationCount = 0U;
};

} // namespace derivean::render::virtualShadowMaps
