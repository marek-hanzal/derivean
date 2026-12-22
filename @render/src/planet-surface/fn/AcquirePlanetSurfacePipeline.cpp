#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"

#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquirePlanetSurfacePipeline(const device::GraphicsDevice& graphicsDevice, bool sky,
                                                      SDL_GPUTextureFormat requestedColorFormat) {
    const device::ShaderLoadSpecification vertexShaderSpecification{
        .resourcePath =
            sky ? "shader/planet-surface/PlanetSurfaceSky.vert" : "shader/planet-surface/PlanetSurface.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = sky ? 0U : 1U,
        .uniformBufferCount = 1U,
    };
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath =
            sky ? "shader/planet-surface/PlanetSurfaceSky.frag" : "shader/planet-surface/PlanetSurface.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = sky ? 5U : 3U,
        .uniformBufferCount = 1U,
    };
    return acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, sky ? "planet-surface-sky" : "planet-surface", requestedColorFormat, vertexShaderSpecification,
        fragmentShaderSpecification, !sky, sky ? SDL_GPU_COMPAREOP_GREATER_OR_EQUAL : SDL_GPU_COMPAREOP_GREATER);
}

} // namespace derivean::render::world
