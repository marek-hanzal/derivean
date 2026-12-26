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
                                                        std::size_t& uploadedBytesOut,
                                                        std::span<const std::uint8_t> suppressOpaqueRoofMask = {});

void finishSurfaceGeometryGpuBufferSubmission(SurfaceGeometryGpuBuffer& buffer, bool wasSubmitted) noexcept;

void drawSurfaceGeometryGpuBuffer(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commands,
                                  PlanetSurfaceUniforms uniforms, const SurfaceGeometryGpuBuffer& buffer,
                                  bool pushFragmentUniforms = true);

} // namespace derivean::render::world
