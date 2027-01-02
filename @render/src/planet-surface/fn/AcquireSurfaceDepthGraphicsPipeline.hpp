#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::render::world {

[[nodiscard]] inline SDL_GPUGraphicsPipelineCreateInfo buildSurfaceDepthGraphicsPipelineDescription(
    SDL_GPUShader* vertexShader, SDL_GPUShader* fragmentShader,
    const SDL_GPUColorTargetDescription& colorTargetDescription, bool enableDepthWrite,
    SDL_GPUCompareOp depthCompareOperation, SDL_GPUCullMode cullMode = SDL_GPU_CULLMODE_NONE) noexcept {
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
    pipelineDescription.vertex_shader = vertexShader;
    pipelineDescription.fragment_shader = fragmentShader;
    pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineDescription.rasterizer_state.cull_mode = cullMode;
    pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    pipelineDescription.rasterizer_state.enable_depth_clip = true;
    pipelineDescription.target_info.color_target_descriptions = &colorTargetDescription;
    pipelineDescription.target_info.num_color_targets = 1U;
    pipelineDescription.target_info.has_depth_stencil_target = true;
    pipelineDescription.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    pipelineDescription.depth_stencil_state.enable_depth_test = true;
    pipelineDescription.depth_stencil_state.enable_depth_write = enableDepthWrite;
    pipelineDescription.depth_stencil_state.compare_op = depthCompareOperation;
    return pipelineDescription;
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireSurfaceDepthGraphicsPipeline(
    const device::GraphicsDevice& graphicsDevice, engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier,
    SDL_GPUTextureFormat requestedColorFormat, const device::ShaderLoadSpecification& vertexShaderSpecification,
    const device::ShaderLoadSpecification& fragmentShaderSpecification, bool enableDepthWrite,
    SDL_GPUCompareOp depthCompareOperation, SDL_GPUCullMode cullMode = SDL_GPU_CULLMODE_NONE) {
    const auto resolvedColorFormat =
        requestedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? requestedColorFormat : graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        cacheIdentifier, resolvedColorFormat,
        [&, resolvedColorFormat, enableDepthWrite, depthCompareOperation, cullMode](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexShaderSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentShaderSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }

            const SDL_GPUColorTargetDescription colorTargetDescription{.format = resolvedColorFormat};
            const SDL_GPUGraphicsPipelineCreateInfo pipelineDescription = buildSurfaceDepthGraphicsPipelineDescription(
                vertexShader.get(), fragmentShader.get(), colorTargetDescription, enableDepthWrite,
                depthCompareOperation, cullMode);
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

} // namespace derivean::render::world
