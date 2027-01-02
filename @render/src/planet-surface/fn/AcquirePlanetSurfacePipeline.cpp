#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

#include <array>
#include <memory>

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
    const std::uint32_t fragmentSamplerCount = isVacuumSkyPipeline ? 2U : 4U;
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

SDL_GPUGraphicsPipeline* acquirePlanetSurfaceSkyAtmospherePipeline(const device::GraphicsDevice& graphicsDevice) {
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "planet-surface-sky-atmosphere-half-resolution", filmicPostProcess::hdrSceneTextureFormat,
        [&](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            const device::ShaderLoadSpecification vertexSpecification{
                .resourcePath = "shader/planet-surface/PlanetSurfaceSky.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .uniformBufferCount = 1U,
            };
            const device::ShaderLoadSpecification fragmentSpecification{
                .resourcePath = "shader/planet-surface/PlanetSurfaceSkyAtmosphere.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 2U,
                .uniformBufferCount = 1U,
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }
            const std::array<SDL_GPUColorTargetDescription, 2U> colorTargets{{
                {.format = filmicPostProcess::hdrSceneTextureFormat},
                {.format = filmicPostProcess::hdrSceneTextureFormat},
            }};
            SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
            pipelineDescription.vertex_shader = vertexShader.get();
            pipelineDescription.fragment_shader = fragmentShader.get();
            pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineDescription.target_info.color_target_descriptions = colorTargets.data();
            pipelineDescription.target_info.num_color_targets = static_cast<std::uint32_t>(colorTargets.size());
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

} // namespace derivean::render::world
