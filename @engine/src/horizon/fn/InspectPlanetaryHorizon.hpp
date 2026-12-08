#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "voxel/type/VoxelColumnSample.hpp"

namespace derivean::engine::world {

struct SimulationWorldState;

voxel::VoxelColumnSample inspectPlanetaryHorizon(
    const SimulationWorldState& worldState,
    const gpu::GpuSurfaceProbeResult& probeResult,
    float viewportAspectRatio,
    bool localDomainsVisible
) noexcept;

} // namespace derivean::engine::world
