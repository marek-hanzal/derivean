#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::archetypeInstances {

inline constexpr device::ShaderLoadSpecification archetypeInstanceVertexSpecification{
    .resourcePath = "shader/archetype-instances/ArchetypeInstance.vert",
    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
    .storageBufferCount = 2U,
    .uniformBufferCount = 2U,
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireArchetypeInstanceDepthPipeline(
    const device::GraphicsDevice& graphicsDevice, world::SurfaceDepthPassMode depthPassMode) {
    return world::acquireDepthOnlySurfacePipeline(graphicsDevice, "archetype-instance-solid",
                                                  archetypeInstanceVertexSpecification, depthPassMode,
                                                  SDL_GPU_CULLMODE_BACK);
}

} // namespace derivean::render::archetypeInstances
