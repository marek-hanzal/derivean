#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::archetypeInstances {

inline constexpr device::ShaderLoadSpecification archetypeInstanceVertexSpecification{
    .resourcePath = "shader/archetype-instances/ArchetypeInstance.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 2U,
    .uniformBufferCount = 2U,
};

inline constexpr device::ShaderLoadSpecification archetypeInstanceFragmentSpecification{
    .resourcePath = "shader/archetype-instances/ArchetypeInstance.frag",
    .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    .samplerCount = 10U,
    .uniformBufferCount = 3U,
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireArchetypeInstanceSolidOpaquePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat, bool reusePrepassDepth) {
    return world::acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice,
        reusePrepassDepth ? "archetype-instance-solid-opaque-depth-equal"
                          : "archetype-instance-solid-opaque-depth-write",
        requestedColorFormat, archetypeInstanceVertexSpecification, archetypeInstanceFragmentSpecification,
        !reusePrepassDepth, reusePrepassDepth ? SDL_GPU_COMPAREOP_EQUAL : SDL_GPU_COMPAREOP_GREATER,
        SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireArchetypeInstanceDoubleSidedOpaquePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    return world::acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "archetype-instance-double-sided-opaque",
                                                      requestedColorFormat, archetypeInstanceVertexSpecification,
                                                      archetypeInstanceFragmentSpecification, true,
                                                      SDL_GPU_COMPAREOP_GREATER, SDL_GPU_CULLMODE_NONE);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireArchetypeInstanceDepthPipeline(
    const device::GraphicsDevice& graphicsDevice, world::SurfaceDepthPassMode depthPassMode) {
    return world::acquireDepthOnlySurfacePipeline(graphicsDevice, "archetype-instance-solid",
                                                  archetypeInstanceVertexSpecification, depthPassMode,
                                                  SDL_GPU_CULLMODE_BACK);
}

} // namespace derivean::render::archetypeInstances
