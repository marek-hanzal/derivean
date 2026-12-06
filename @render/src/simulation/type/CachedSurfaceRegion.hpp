#pragma once

#include "gpu/type/GpuSurfaceCellState.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

struct CachedSurfaceRegion {
    engine::voxel::SurfaceAnchor surfaceAnchor{};
    double savedElapsedTimeSeconds = 0.0;
    std::uint64_t lastUsedSequenceNumber = 0ULL;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCellStates;
};

} // namespace derivean::render::simulation
