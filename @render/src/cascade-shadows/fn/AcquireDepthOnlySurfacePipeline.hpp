#pragma once

#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::render::world {

// Builds and caches a depth-only D32_FLOAT graphics pipeline (zero color targets, empty SurfaceDepthOnly.frag)
// for either standard [0, 1] shadow cascade rasterization (LESS) or reversed-Z camera depth prepass (GREATER).
// Shared across GpuTerrainMeshlet, GpuFluid, and DynamicSurfaceVoxel shadow cascade passes.
[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireDepthOnlySurfacePipeline(
    const device::GraphicsDevice& graphicsDevice,
    engine::stringIdentifier::CompileTimeStringIdentifier cacheBaseIdentifier,
    const device::ShaderLoadSpecification& vertexShaderSpecification, SurfaceDepthPassMode depthPassMode,
    SDL_GPUCullMode cullMode = SDL_GPU_CULLMODE_BACK,
    engine::stringIdentifier::CompileTimeStringIdentifier fragmentResourcePath =
        "shader/planet-surface/SurfaceDepthOnly.frag") {
    const bool isShadowCascade = depthPassMode == SurfaceDepthPassMode::ShadowCascade;
    const SDL_GPUCompareOp depthCompareOperation = isShadowCascade ? SDL_GPU_COMPAREOP_LESS : SDL_GPU_COMPAREOP_GREATER;
    constexpr engine::stringIdentifier::StringIdentifier shadowDepthSuffixIdentifier =
        engine::stringIdentifier::makeCompileTimeStringIdentifier("-shadow-depth");
    constexpr engine::stringIdentifier::StringIdentifier prepassDepthSuffixIdentifier =
        engine::stringIdentifier::makeCompileTimeStringIdentifier("-prepass-depth");
    const engine::stringIdentifier::StringIdentifier baseIdentifier =
        engine::stringIdentifier::registerDebugStringIdentifier(cacheBaseIdentifier);
    const engine::stringIdentifier::StringIdentifier cacheKey = engine::stringIdentifier::combineStringIdentifiers(
        baseIdentifier, isShadowCascade ? shadowDepthSuffixIdentifier : prepassDepthSuffixIdentifier);
    return graphicsDevice.acquireCachedGraphicsPipeline(
        cacheKey, SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
        [&, depthCompareOperation, cullMode, fragmentResourcePath](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            const device::ShaderLoadSpecification depthOnlyFragmentSpecification{
                .resourcePath = fragmentResourcePath,
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexShaderSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(depthOnlyFragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }
            SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
            pipelineDescription.vertex_shader = vertexShader.get();
            pipelineDescription.fragment_shader = fragmentShader.get();
            pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineDescription.rasterizer_state.cull_mode = cullMode;
            pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
            pipelineDescription.rasterizer_state.enable_depth_clip = !isShadowCascade;
            pipelineDescription.target_info.color_target_descriptions = nullptr;
            pipelineDescription.target_info.num_color_targets = 0U;
            pipelineDescription.target_info.has_depth_stencil_target = true;
            pipelineDescription.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
            pipelineDescription.depth_stencil_state.enable_depth_test = true;
            pipelineDescription.depth_stencil_state.enable_depth_write = true;
            pipelineDescription.depth_stencil_state.compare_op = depthCompareOperation;
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

} // namespace derivean::render::world
