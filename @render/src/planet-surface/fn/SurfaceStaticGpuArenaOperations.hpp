#pragma once

#include "planet-surface/schema/SurfaceGeometryGpuBuffer.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <span>

namespace derivean::render::world {

[[nodiscard]] bool canUploadSurfaceChunksViaPersistentArena(
    std::span<const CachedSurfaceChunkGeometry* const> chunks) noexcept;

[[nodiscard]] bool uploadSurfaceChunksViaPersistentArena(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                                         SurfaceGeometryGpuBuffer& buffer,
                                                         std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                                         std::size_t& uploadedBytesOut,
                                                         std::span<const std::uint8_t> suppressOpaqueRoofMask = {});

void finishSurfaceStaticArenaSubmission(SurfaceStaticGpuArenaState& arenaState, bool wasSubmitted) noexcept;

} // namespace derivean::render::world
