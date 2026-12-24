#include "planet-surface/fn/AcquirePlanetWaterSurfacePipeline.hpp"

#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"

#include <array>
#include <memory>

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
                                               SDL_GPU_COMPAREOP_GREATER, SDL_GPU_CULLMODE_BACK);
}

SDL_GPUGraphicsPipeline* acquireOpaqueDepthCopyPipeline(const device::GraphicsDevice& graphicsDevice,
                                                        SDL_GPUTextureFormat colorFormat) {
    const SDL_GPUTextureFormat resolvedColorFormat =
        colorFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? colorFormat : SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "planet-surface-opaque-scene-downsample", resolvedColorFormat,
        [&, resolvedColorFormat](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            const device::ShaderLoadSpecification vertexSpecification{
                .resourcePath = "shader/planet-surface/CopyOpaqueDepth.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            };
            const device::ShaderLoadSpecification fragmentSpecification{
                .resourcePath = "shader/planet-surface/CopyOpaqueDepth.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 2U,
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }
            const std::array<SDL_GPUColorTargetDescription, 2U> colorTargetDescriptions{{
                {.format = resolvedColorFormat},
                {.format = SDL_GPU_TEXTUREFORMAT_R32_FLOAT},
            }};
            SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
            pipelineDescription.vertex_shader = vertexShader.get();
            pipelineDescription.fragment_shader = fragmentShader.get();
            pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineDescription.target_info.color_target_descriptions = colorTargetDescriptions.data();
            pipelineDescription.target_info.num_color_targets =
                static_cast<std::uint32_t>(colorTargetDescriptions.size());
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

} // namespace derivean::render::world
