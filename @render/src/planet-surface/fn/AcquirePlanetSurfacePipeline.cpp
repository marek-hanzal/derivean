#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"

#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquirePlanetSurfacePipeline(const device::GraphicsDevice& graphicsDevice,
                                                      PlanetSurfacePipelineKind pipelineKind,
                                                      SDL_GPUTextureFormat requestedColorFormat) {
    const bool isSkyPipeline = pipelineKind != PlanetSurfacePipelineKind::Surface;
    const bool isVacuumSkyPipeline = pipelineKind == PlanetSurfacePipelineKind::VacuumSky;
    const device::ShaderLoadSpecification vertexShaderSpecification{
        .resourcePath =
            isSkyPipeline ? "shader/planet-surface/PlanetSurfaceSky.vert" : "shader/planet-surface/PlanetSurface.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = isSkyPipeline ? 0U : 1U,
        .uniformBufferCount = 1U,
    };
    const char* fragmentResourcePath = "shader/planet-surface/PlanetSurface.frag";
    const char* pipelineLabel = "planet-surface";
    std::uint32_t fragmentSamplerCount = 3U;
    if (isVacuumSkyPipeline) {
        fragmentResourcePath = "shader/planet-surface/PlanetSurfaceVacuumSky.frag";
        pipelineLabel = "planet-surface-vacuum-sky";
        fragmentSamplerCount = 3U;
    } else if (isSkyPipeline) {
        fragmentResourcePath = "shader/planet-surface/PlanetSurfaceSky.frag";
        pipelineLabel = "planet-surface-sky";
        fragmentSamplerCount = 5U;
    }
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = fragmentResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = fragmentSamplerCount,
        .uniformBufferCount = 1U,
    };
    return acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, pipelineLabel, requestedColorFormat, vertexShaderSpecification, fragmentShaderSpecification,
        !isSkyPipeline, isSkyPipeline ? SDL_GPU_COMPAREOP_GREATER_OR_EQUAL : SDL_GPU_COMPAREOP_GREATER);
}

} // namespace derivean::render::world
