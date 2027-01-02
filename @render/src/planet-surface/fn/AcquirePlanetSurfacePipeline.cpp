#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"

#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquirePlanetSurfacePipeline(const device::GraphicsDevice& graphicsDevice,
                                                      PlanetSurfacePipelineKind pipelineKind,
                                                      SDL_GPUTextureFormat requestedColorFormat) {
    const bool isVacuumSkyPipeline = pipelineKind == PlanetSurfacePipelineKind::VacuumSky;
    const device::ShaderLoadSpecification vertexShaderSpecification{
        .resourcePath = "shader/planet-surface/PlanetSurfaceSky.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 0U,
        .uniformBufferCount = 1U,
    };
    const engine::stringIdentifier::CompileTimeStringIdentifier fragmentResourcePath =
        isVacuumSkyPipeline
            ? engine::stringIdentifier::CompileTimeStringIdentifier{"shader/planet-surface/PlanetSurfaceVacuumSky.frag"}
            : engine::stringIdentifier::CompileTimeStringIdentifier{"shader/planet-surface/PlanetSurfaceSky.frag"};
    const engine::stringIdentifier::CompileTimeStringIdentifier pipelineLabel =
        isVacuumSkyPipeline ? engine::stringIdentifier::CompileTimeStringIdentifier{"planet-surface-vacuum-sky"}
                            : engine::stringIdentifier::CompileTimeStringIdentifier{"planet-surface-sky"};
    const std::uint32_t fragmentSamplerCount = isVacuumSkyPipeline ? 2U : 5U;
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = fragmentResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = fragmentSamplerCount,
        .uniformBufferCount = 1U,
    };
    return acquireSurfaceDepthGraphicsPipeline(graphicsDevice, pipelineLabel, requestedColorFormat,
                                               vertexShaderSpecification, fragmentShaderSpecification, false,
                                               SDL_GPU_COMPAREOP_GREATER_OR_EQUAL, SDL_GPU_CULLMODE_NONE);
}

} // namespace derivean::render::world
