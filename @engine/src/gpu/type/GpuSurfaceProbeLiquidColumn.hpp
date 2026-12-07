#pragma once

namespace derivean::engine::gpu {

struct GpuSurfaceProbeLiquidColumn {
    float surfaceHeightMeters;
    // Negative when the corresponding position lies outside the sampled D0 grid.
    float liquidDepthMeters;
};

static_assert(sizeof(GpuSurfaceProbeLiquidColumn) == 2U * sizeof(float));

} // namespace derivean::engine::gpu
