#include "archetype-fluid/fn/AcquireArchetypeFluidPipelines.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"

#include <array>
#include <memory>
#include <string_view>

namespace derivean::render::archetypeFluid {
namespace {

[[nodiscard]] SDL_GPUGraphicsPipeline* acquireDepthTestedFluidPipeline(
    const device::GraphicsDevice& graphicsDevice, std::string_view cacheName, SDL_GPUTextureFormat requestedColorFormat,
    const device::ShaderLoadSpecification& vertexSpecification,
    const device::ShaderLoadSpecification& fragmentSpecification) {
    const SDL_GPUTextureFormat resolvedFormat =
        requestedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? requestedColorFormat : graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        cacheName, resolvedFormat, [&, resolvedFormat](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }
            const SDL_GPUColorTargetDescription colorTargetDescription{.format = resolvedFormat};
            SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
            pipelineDescription.vertex_shader = vertexShader.get();
            pipelineDescription.fragment_shader = fragmentShader.get();
            pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_BACK;
            pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
            pipelineDescription.rasterizer_state.enable_depth_clip = true;
            pipelineDescription.target_info.color_target_descriptions = &colorTargetDescription;
            pipelineDescription.target_info.num_color_targets = 1U;
            pipelineDescription.target_info.has_depth_stencil_target = true;
            pipelineDescription.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
            pipelineDescription.depth_stencil_state.enable_depth_test = true;
            pipelineDescription.depth_stencil_state.enable_depth_write = true;
            pipelineDescription.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

} // namespace

SDL_GPUGraphicsPipeline* acquireOpaqueFluidPipeline(const device::GraphicsDevice& graphicsDevice,
                                                    SDL_GPUTextureFormat requestedColorFormat) {
    constexpr device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = "shader/archetype-fluid/ArchetypeOpaqueFluid.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 2U,
    };
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/archetype-fluid/ArchetypeOpaqueFluid.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 10U,
        .uniformBufferCount = 4U,
    };
    return acquireDepthTestedFluidPipeline(graphicsDevice, "archetype-fluid-opaque", requestedColorFormat,
                                           vertexSpecification, fragmentSpecification);
}

SDL_GPUGraphicsPipeline* acquireOpaqueFluidDepthPipeline(const device::GraphicsDevice& graphicsDevice,
                                                         world::SurfaceDepthPassMode depthPassMode) {
    constexpr device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = "shader/archetype-fluid/ArchetypeOpaqueFluidDepthOnly.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 2U,
    };
    return world::acquireDepthOnlySurfacePipeline(graphicsDevice, "archetype-fluid-opaque", vertexSpecification,
                                                  depthPassMode, SDL_GPU_CULLMODE_BACK,
                                                  "shader/archetype-fluid/ArchetypeOpaqueFluidDepthOnly.frag");
}

SDL_GPUGraphicsPipeline* acquireTranslucentFluidPipeline(const device::GraphicsDevice& graphicsDevice,
                                                         SDL_GPUTextureFormat requestedColorFormat) {
    constexpr device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = "shader/archetype-fluid/ArchetypeTranslucentFluid.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .samplerCount = 2U,
        .storageBufferCount = 1U,
        .uniformBufferCount = 2U,
    };
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/archetype-fluid/ArchetypeTranslucentFluid.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 12U,
        .uniformBufferCount = 3U,
    };
    return acquireDepthTestedFluidPipeline(graphicsDevice, "archetype-fluid-translucent", requestedColorFormat,
                                           vertexSpecification, fragmentSpecification);
}

SDL_GPUGraphicsPipeline* acquireOpaqueSceneDownsamplePipeline(const device::GraphicsDevice& graphicsDevice,
                                                              SDL_GPUTextureFormat requestedColorFormat) {
    const SDL_GPUTextureFormat resolvedFormat =
        requestedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? requestedColorFormat : archetypeFluidHdrColorFormat;
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "archetype-fluid-opaque-scene-downsample", resolvedFormat, [&, resolvedFormat](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            constexpr device::ShaderLoadSpecification vertexSpecification{
                .resourcePath = "shader/hdr-bloom/HdrBloomFullscreen.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            };
            constexpr device::ShaderLoadSpecification fragmentSpecification{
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
                {.format = resolvedFormat},
                {.format = archetypeFluidDepthCopyFormat},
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

} // namespace derivean::render::archetypeFluid
