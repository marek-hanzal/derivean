#pragma once

#include <cstdint>

namespace derivean::render::virtualTerrainTexturing {

// Live per-frame occupancy, cache hit ratio, invalidation counts, BC7 compression status, VRAM footprint, and timing
// telemetry for Sparse Virtual Terrain Texturing.
struct VirtualTerrainTexturingTelemetry {
    std::uint32_t requestedPageCount = 0U;
    std::uint32_t cachedHitPageCount = 0U;
    std::uint32_t bakedDirtyPageCount = 0U;
    std::uint32_t allocatedPhysicalPages = 0U;
    std::uint32_t evictedPhysicalPages = 0U;
    std::uint32_t pendingBudgetDeferredPages = 0U;
    double pageCacheHitRate = 0.0;
    double svtPassMilliseconds = 0.0;
    std::uint64_t fullInvalidationCount = 0U;
    std::uint64_t regionalInvalidationCount = 0U;
    std::uint64_t compressedPageUploadCount = 0U;
    std::uint64_t physicalAtlasBytes = 0U;
    std::uint64_t totalAllocatedGpuBytes = 0U;
    bool compressedAtlasEnabled = false;
    bool active = false;
};

} // namespace derivean::render::virtualTerrainTexturing
