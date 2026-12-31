#pragma once

#include <cstddef>

namespace derivean::sandbox {

struct SandboxRenderStatistics {
    std::size_t visibleChunkCount = 0U;
    std::size_t activeVolumetricTileCount = 0U;
    std::size_t activeFluidTileCount = 0U;
    std::size_t activeTerrainTriangleCount = 0U;
    std::size_t activeTerrainDrawCallCount = 0U;
    double lastTileBakeMilliseconds = 0.0;
    double lastGpuEncodeMilliseconds = 0.0;
};

} // namespace derivean::sandbox
