#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::world {

inline constexpr device::ShaderLoadSpecification breaklineMeshletVertexSpecification{
    .resourcePath = "shader/three-band-terrain/BreaklineMeshlet.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 1U,
    .uniformBufferCount = 2U,
};

inline constexpr device::ShaderLoadSpecification breaklineMeshletFragmentSpecification{
    .resourcePath = "shader/three-band-terrain/BreaklineMeshlet.frag",
    .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    .samplerCount = 10U,
    .storageBufferCount = 1U,
    .uniformBufferCount = 3U,
};

inline constexpr device::ShaderLoadSpecification horizonEnvelopeRingVertexSpecification{
    .resourcePath = "shader/three-band-terrain/HorizonEnvelopeRing.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 1U,
    .uniformBufferCount = 1U,
};

inline constexpr device::ShaderLoadSpecification horizonEnvelopeRingFragmentSpecification{
    .resourcePath = "shader/three-band-terrain/HorizonEnvelopeRing.frag",
    .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    .samplerCount = 8U,
    .uniformBufferCount = 2U,
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireBreaklineMeshletOpaquePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-breakline-meshlet-opaque",
                                               requestedColorFormat, breaklineMeshletVertexSpecification,
                                               breaklineMeshletFragmentSpecification, true, SDL_GPU_COMPAREOP_GREATER,
                                               SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireBreaklineMeshletDepthPipeline(
    const device::GraphicsDevice& graphicsDevice, SurfaceDepthPassMode depthPassMode) {
    return acquireDepthOnlySurfacePipeline(graphicsDevice, "planet-surface-breakline-meshlet",
                                           breaklineMeshletVertexSpecification, depthPassMode, SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireHorizonEnvelopeRingOpaquePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-horizon-envelope-ring-opaque",
                                               requestedColorFormat, horizonEnvelopeRingVertexSpecification,
                                               horizonEnvelopeRingFragmentSpecification, true,
                                               SDL_GPU_COMPAREOP_GREATER, SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireHorizonEnvelopeRingPrepassPipeline(
    const device::GraphicsDevice& graphicsDevice) {
    return acquireDepthOnlySurfacePipeline(graphicsDevice, "planet-surface-horizon-envelope-ring",
                                           horizonEnvelopeRingVertexSpecification,
                                           SurfaceDepthPassMode::CameraDepthPrepass, SDL_GPU_CULLMODE_BACK);
}

} // namespace derivean::render::world
