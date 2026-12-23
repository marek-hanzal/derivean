#include "planet-surface/fn/AcquirePlanetWaterSurfacePipeline.hpp"

#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquirePlanetWaterSurfacePipeline(const device::GraphicsDevice& graphicsDevice,
                                                           SDL_GPUTextureFormat requestedColorFormat) {
    const device::ShaderLoadSpecification vertexShaderSpecification{
        .resourcePath = "shader/planet-surface/PlanetWaterSurface.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 2U,
    };
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = "shader/planet-surface/PlanetWaterSurface.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 9U,
        .uniformBufferCount = 2U,
    };
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "planet-surface-water", requestedColorFormat,
                                               vertexShaderSpecification, fragmentShaderSpecification, true,
                                               SDL_GPU_COMPAREOP_GREATER);
}

} // namespace derivean::render::world
