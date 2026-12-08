#pragma once

#include "simulation/type/InPlaceSurfaceBufferWrites.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

struct GpuSimulationResources;

// Record one copy per requested buffer still in the protected slot. Publish writable indices
// together after recording the copies, so later passes use the detached buffers on this command buffer.
bool prepareSurfaceBufferWrites(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    InPlaceSurfaceBufferWrites writes
) noexcept;

} // namespace derivean::render::simulation
