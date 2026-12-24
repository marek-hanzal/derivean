#pragma once

#include "planet-surface/schema/SurfaceGeometryDrawCounts.hpp"
#include "planet-surface/schema/SurfaceStaticGpuArena.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

struct SurfaceGeometryGpuBuffer {
    SDL_GPUBuffer* storageBuffer = nullptr;
    SDL_GPUTransferBuffer* transferBuffer = nullptr;
    std::uint32_t capacityBytes = 0U;
    std::uint32_t transferCapacityBytes = 0U;
    SurfaceGeometryDrawCounts drawCounts{};
    SurfaceStaticGpuArenaState arenaState{};
};

} // namespace derivean::render::world
