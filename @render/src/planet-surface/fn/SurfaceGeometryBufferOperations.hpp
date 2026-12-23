#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceGeometryGpuBuffer.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <span>

namespace derivean::render::world {

void releaseSurfaceGeometryGpuBuffer(SDL_GPUDevice* device, SurfaceGeometryGpuBuffer& buffer) noexcept;

[[nodiscard]] bool uploadCachedSurfaceChunksToGpuBuffer(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commands,
                                                        SurfaceGeometryGpuBuffer& buffer,
                                                        std::span<const CachedSurfaceChunkGeometry* const> chunks,
                                                        std::size_t& uploadedBytesOut);

void drawSurfaceGeometryGpuBuffer(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                  PlanetSurfaceUniforms uniforms, const SurfaceGeometryGpuBuffer& buffer);

void drawWaterSurfaceGeometryGpuBuffer(SDL_GPURenderPass* renderPass, const SurfaceGeometryGpuBuffer& buffer);

} // namespace derivean::render::world
