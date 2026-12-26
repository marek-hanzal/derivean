#pragma once

#include "planet-surface/schema/SurfaceGeometryDrawCounts.hpp"
#include "planet-surface/schema/SurfaceGeometryGpuBuffer.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::render::world::detail {

[[nodiscard]] bool stageAndUploadFullArenaSnapshot(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                                   SurfaceGeometryGpuBuffer& buffer,
                                                   std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                                   const SurfaceGeometryDrawCounts& counts,
                                                   std::size_t& uploadedBytesOut,
                                                   std::uint32_t minimumStorageCapacityBytes = 0U,
                                                   std::span<const std::uint8_t> suppressOpaqueRoofMask = {});

[[nodiscard]] bool stageAndUploadIncrementalArenaDelta(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                                       SurfaceGeometryGpuBuffer& buffer,
                                                       std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                                       std::span<const std::size_t> dirtyChunkIndices,
                                                       const SurfaceGeometryDrawCounts& counts,
                                                       std::uint32_t transientWordCount, std::size_t& uploadedBytesOut,
                                                       std::span<const std::uint8_t> suppressOpaqueRoofMask = {});

} // namespace derivean::render::world::detail
