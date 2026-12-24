#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"

#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

#include <array>
#include <memory>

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
    std::uint32_t fragmentSamplerCount = 10U;
    std::uint32_t fragmentUniformBufferCount = 2U;
    if (isVacuumSkyPipeline) {
        fragmentResourcePath = "shader/planet-surface/PlanetSurfaceVacuumSky.frag";
        pipelineLabel = "planet-surface-vacuum-sky";
        fragmentSamplerCount = 3U;
        fragmentUniformBufferCount = 1U;
    } else if (isSkyPipeline) {
        fragmentResourcePath = "shader/planet-surface/PlanetSurfaceSky.frag";
        pipelineLabel = "planet-surface-sky";
        fragmentSamplerCount = 5U;
        fragmentUniformBufferCount = 1U;
    }
    const device::ShaderLoadSpecification fragmentShaderSpecification{
        .resourcePath = fragmentResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = fragmentSamplerCount,
        .uniformBufferCount = fragmentUniformBufferCount,
    };
    return acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, pipelineLabel, requestedColorFormat, vertexShaderSpecification, fragmentShaderSpecification,
        !isSkyPipeline, isSkyPipeline ? SDL_GPU_COMPAREOP_GREATER_OR_EQUAL : SDL_GPU_COMPAREOP_GREATER,
        isSkyPipeline ? SDL_GPU_CULLMODE_NONE : SDL_GPU_CULLMODE_BACK);
}

SDL_GPUGraphicsPipeline* acquirePlanetSurfaceSkyAtmospherePipeline(const device::GraphicsDevice& graphicsDevice) {
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "planet-surface-sky-atmosphere-half-resolution", hdrSceneTextureFormat, [&](SDL_GPUDevice* deviceHandle) {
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
                {.format = hdrSceneTextureFormat},
                {.format = hdrSceneTextureFormat},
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
