// Cohesion note (420 lines): acquires and caches every SDL_GPU compute and graphics pipeline owned by the Unified
// Multi-Scale GPU Fluid Pipeline (#789 Layer A/B/C, #724 Shoreline Wavelets, #730 Caustics & Underwater God-Rays).
#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "unified-fluid/constant/UnifiedFluidConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <memory>
#include <span>

namespace derivean::render::unifiedFluid {

struct UnifiedFluidPipelineSet {
    // Layer A: 2D Shallow-Water Clipmap.
    SDL_GPUComputePipeline* shallowWaterInitializePipeline = nullptr;
    SDL_GPUComputePipeline* shallowWaterPipeFluxPipeline = nullptr;
    SDL_GPUComputePipeline* shallowWaterIntegratePipeline = nullptr;

    // #724 Shoreline Water Surface Wavelets.
    SDL_GPUComputePipeline* waveletSpectrumUpdatePipeline = nullptr;
    SDL_GPUComputePipeline* waveletFieldReconstructPipeline = nullptr;

    // Layer B: Local 3D PBF/MLS-MPM over Band A Sparse 3D SDF.
    SDL_GPUComputePipeline* clearParticleGridPipeline = nullptr;
    SDL_GPUComputePipeline* emitParticlesPipeline = nullptr;
    SDL_GPUComputePipeline* particleToGridPipeline = nullptr;
    SDL_GPUComputePipeline* updateParticleGridPipeline = nullptr;
    SDL_GPUComputePipeline* gridToParticleCollidePipeline = nullptr;

    // Layer C: Narrow-Range Bilateral Depth Filter & Seamless Composite (Truong & Yuksel 2018).
    SDL_GPUGraphicsPipeline* splatParticleDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* splatParticleThicknessPipeline = nullptr;
    SDL_GPUComputePipeline* narrowRangeDepthFilterPipeline = nullptr;
    SDL_GPUGraphicsPipeline* compositeNarrowRangeHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* compositeNarrowRangeSdrPipeline = nullptr;

    // #730 Analytic Refractive Caustics & Underwater Volumetric God-Rays.
    SDL_GPUGraphicsPipeline* submergedCausticsHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* submergedCausticsSdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* underwaterExtinctionHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* underwaterExtinctionSdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* underwaterGodRaysHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* underwaterGodRaysSdrPipeline = nullptr;

    SDL_GPUTextureFormat fallbackSdrColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;

    [[nodiscard]] bool isComplete() const noexcept {
        return shallowWaterInitializePipeline != nullptr && shallowWaterPipeFluxPipeline != nullptr &&
               shallowWaterIntegratePipeline != nullptr && waveletSpectrumUpdatePipeline != nullptr &&
               waveletFieldReconstructPipeline != nullptr && clearParticleGridPipeline != nullptr &&
               emitParticlesPipeline != nullptr && particleToGridPipeline != nullptr &&
               updateParticleGridPipeline != nullptr && gridToParticleCollidePipeline != nullptr &&
               splatParticleDepthPipeline != nullptr && splatParticleThicknessPipeline != nullptr &&
               narrowRangeDepthFilterPipeline != nullptr && compositeNarrowRangeHdrPipeline != nullptr &&
               compositeNarrowRangeSdrPipeline != nullptr && submergedCausticsHdrPipeline != nullptr &&
               submergedCausticsSdrPipeline != nullptr && underwaterExtinctionHdrPipeline != nullptr &&
               underwaterExtinctionSdrPipeline != nullptr && underwaterGodRaysHdrPipeline != nullptr &&
               underwaterGodRaysSdrPipeline != nullptr;
    }
};

namespace detail {

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireFullscreenBlendPipeline(
    const device::GraphicsDevice& graphicsDevice, engine::stringIdentifier::CompileTimeStringIdentifier cacheKey,
    const device::ShaderLoadSpecification& fragmentSpecification, SDL_GPUTextureFormat colorTargetFormat,
    const SDL_GPUColorTargetBlendState& blendState) {
    const SDL_GPUTextureFormat resolvedFormat =
        colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? colorTargetFormat : graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        cacheKey, resolvedFormat, [&, resolvedFormat](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                if (shaderHandle != nullptr) {
                    SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
                }
            };
            constexpr device::ShaderLoadSpecification vertexSpecification{
                .resourcePath = "shader/filmic-post-process/FullscreenTriangle.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }
            const SDL_GPUColorTargetDescription targetDescription{
                .format = resolvedFormat,
                .blend_state = blendState,
            };
            SDL_GPUGraphicsPipelineCreateInfo createInformation{};
            createInformation.vertex_shader = vertexShader.get();
            createInformation.fragment_shader = fragmentShader.get();
            createInformation.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            createInformation.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            createInformation.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            createInformation.target_info.num_color_targets = 1U;
            createInformation.target_info.color_target_descriptions = &targetDescription;
            createInformation.target_info.has_depth_stencil_target = false;
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &createInformation);
        });
}

} // namespace detail

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireUnifiedFluidCompositeNarrowRangePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat colorTargetFormat) {
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/unified-fluid/CompositeNarrowRangeFluidSurface.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 4U,
        .uniformBufferCount = 3U,
    };
    const SDL_GPUColorTargetBlendState alphaBlendState{
        .src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA,
        .dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA,
        .color_blend_op = SDL_GPU_BLENDOP_ADD,
        .src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO,
        .dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .alpha_blend_op = SDL_GPU_BLENDOP_ADD,
        .color_write_mask = SDL_GPU_COLORCOMPONENT_R | SDL_GPU_COLORCOMPONENT_G | SDL_GPU_COLORCOMPONENT_B,
        .enable_blend = true,
        .enable_color_write_mask = true,
    };
    return detail::acquireFullscreenBlendPipeline(graphicsDevice, unifiedFluidCompositeNarrowRangePipelineKey,
                                                  fragmentSpecification, colorTargetFormat, alphaBlendState);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireUnifiedFluidSubmergedCausticsPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat colorTargetFormat) {
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/unified-fluid/ApplySubmergedCaustics.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 7U,
        .storageBufferCount = 4U,
        .uniformBufferCount = 4U,
    };
    const SDL_GPUColorTargetBlendState multiplicativeBlendState{
        .src_color_blendfactor = SDL_GPU_BLENDFACTOR_DST_COLOR,
        .dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ZERO,
        .color_blend_op = SDL_GPU_BLENDOP_ADD,
        .src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO,
        .dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .alpha_blend_op = SDL_GPU_BLENDOP_ADD,
        .color_write_mask = SDL_GPU_COLORCOMPONENT_R | SDL_GPU_COLORCOMPONENT_G | SDL_GPU_COLORCOMPONENT_B,
        .enable_blend = true,
        .enable_color_write_mask = true,
    };
    return detail::acquireFullscreenBlendPipeline(graphicsDevice, unifiedFluidSubmergedCausticsPipelineKey,
                                                  fragmentSpecification, colorTargetFormat, multiplicativeBlendState);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireUnifiedFluidUnderwaterExtinctionPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat colorTargetFormat) {
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/unified-fluid/CompositeUnderwaterExtinction.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .storageBufferCount = 1U,
        .uniformBufferCount = 2U,
    };
    const SDL_GPUColorTargetBlendState multiplicativeBlendState{
        .src_color_blendfactor = SDL_GPU_BLENDFACTOR_DST_COLOR,
        .dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ZERO,
        .color_blend_op = SDL_GPU_BLENDOP_ADD,
        .src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO,
        .dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .alpha_blend_op = SDL_GPU_BLENDOP_ADD,
        .color_write_mask = SDL_GPU_COLORCOMPONENT_R | SDL_GPU_COLORCOMPONENT_G | SDL_GPU_COLORCOMPONENT_B,
        .enable_blend = true,
        .enable_color_write_mask = true,
    };
    return detail::acquireFullscreenBlendPipeline(graphicsDevice, unifiedFluidUnderwaterExtinctionPipelineKey,
                                                  fragmentSpecification, colorTargetFormat, multiplicativeBlendState);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireUnifiedFluidUnderwaterGodRaysPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat colorTargetFormat) {
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/unified-fluid/CompositeUnderwaterGodRays.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 6U,
        .storageBufferCount = 1U,
        .uniformBufferCount = 4U,
    };
    const SDL_GPUColorTargetBlendState additiveBlendState{
        .src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .color_blend_op = SDL_GPU_BLENDOP_ADD,
        .src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO,
        .dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .alpha_blend_op = SDL_GPU_BLENDOP_ADD,
        .color_write_mask = SDL_GPU_COLORCOMPONENT_R | SDL_GPU_COLORCOMPONENT_G | SDL_GPU_COLORCOMPONENT_B,
        .enable_blend = true,
        .enable_color_write_mask = true,
    };
    return detail::acquireFullscreenBlendPipeline(graphicsDevice, unifiedFluidUnderwaterGodRaysPipelineKey,
                                                  fragmentSpecification, colorTargetFormat, additiveBlendState);
}

namespace detail {

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireParticleSplatGraphicsPipeline(
    const device::GraphicsDevice& graphicsDevice, engine::stringIdentifier::CompileTimeStringIdentifier pipelineKey,
    SDL_GPUTextureFormat cacheFormat, const device::ShaderLoadSpecification& fragmentSpecification,
    std::span<const SDL_GPUColorTargetDescription> colorTargets, bool enableDepthWrite) {
    return graphicsDevice.acquireCachedGraphicsPipeline(pipelineKey, cacheFormat, [&](SDL_GPUDevice* deviceHandle) {
        const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
            if (shaderHandle != nullptr) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            }
        };
        const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
            graphicsDevice.createEmbeddedShader({
                .resourcePath = "shader/unified-fluid/SplatFluidParticles.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .storageBufferCount = 2U,
                .uniformBufferCount = 2U,
            }),
            releaseShader);
        const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
            graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
        if (!vertexShader || !fragmentShader) {
            return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
        }
        SDL_GPUGraphicsPipelineCreateInfo createInformation{};
        createInformation.vertex_shader = vertexShader.get();
        createInformation.fragment_shader = fragmentShader.get();
        createInformation.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
        createInformation.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
        createInformation.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
        createInformation.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
        createInformation.depth_stencil_state.enable_depth_test = true;
        createInformation.depth_stencil_state.enable_depth_write = enableDepthWrite;
        createInformation.target_info.num_color_targets = static_cast<std::uint32_t>(colorTargets.size());
        createInformation.target_info.color_target_descriptions = colorTargets.data();
        createInformation.target_info.has_depth_stencil_target = true;
        createInformation.target_info.depth_stencil_format = unifiedFluidDepthFormat;
        return SDL_CreateGPUGraphicsPipeline(deviceHandle, &createInformation);
    });
}

} // namespace detail

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireUnifiedFluidSplatParticleDepthPipeline(
    const device::GraphicsDevice& graphicsDevice) {
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/unified-fluid/SplatFluidParticlesDepth.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    };
    const std::array<SDL_GPUColorTargetDescription, 2U> colorTargets{{
        {.format = unifiedFluidSingleFloatFormat},
        {.format = unifiedFluidHalfFourFormat},
    }};
    return detail::acquireParticleSplatGraphicsPipeline(graphicsDevice, unifiedFluidSplatDepthPipelineKey,
                                                        unifiedFluidSingleFloatFormat, fragmentSpecification,
                                                        colorTargets, true);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireUnifiedFluidSplatParticleThicknessPipeline(
    const device::GraphicsDevice& graphicsDevice) {
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/unified-fluid/SplatFluidParticlesThickness.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    const SDL_GPUColorTargetBlendState additiveBlend{
        .src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .color_blend_op = SDL_GPU_BLENDOP_ADD,
        .src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
        .alpha_blend_op = SDL_GPU_BLENDOP_ADD,
        .enable_blend = true,
    };
    const std::array<SDL_GPUColorTargetDescription, 1U> thicknessTargets{{
        {.format = unifiedFluidHalfSingleFormat, .blend_state = additiveBlend},
    }};
    return detail::acquireParticleSplatGraphicsPipeline(graphicsDevice, unifiedFluidSplatThicknessPipelineKey,
                                                        unifiedFluidHalfSingleFormat, fragmentSpecification,
                                                        thicknessTargets, false);
}

[[nodiscard]] inline UnifiedFluidPipelineSet acquireUnifiedFluidPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    UnifiedFluidPipelineSet pipelines{};
    pipelines.fallbackSdrColorFormat = graphicsDevice.swapchainFormat();

    pipelines.shallowWaterInitializePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/ShallowWaterClipmapInit.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 4U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 3U,
    });
    pipelines.shallowWaterPipeFluxPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/ShallowWaterPipeFlux.comp",
        .readOnlyStorageTextureCount = 3U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    pipelines.shallowWaterIntegratePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/ShallowWaterIntegrateAndFlowPatch.comp",
        .readWriteStorageBufferCount = 2U,
        .readOnlyStorageTextureCount = 4U,
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    pipelines.waveletSpectrumUpdatePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/UpdateShorelineWaveletSpectrum.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 3U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 3U,
    });
    pipelines.waveletFieldReconstructPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/ReconstructShorelineWaveletField.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 3U,
    });
    pipelines.clearParticleGridPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/ClearFluidParticleGrid.comp",
        .readWriteStorageBufferCount = 5U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.emitParticlesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/EmitFluidParticlesFromShallowWater.comp",
        .readWriteStorageBufferCount = 3U,
        .readOnlyStorageTextureCount = 3U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    pipelines.particleToGridPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/ParticleToGridFluidTransfer.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.updateParticleGridPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/UpdateFluidParticleGrid.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 4U,
        .threadCountY = 4U,
        .threadCountZ = 4U,
        .samplerCount = 1U,
    });
    pipelines.gridToParticleCollidePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/GridToParticleAndCollideFluid.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 4U,
        .readOnlyStorageTextureCount = 3U,
        .uniformBufferCount = 2U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    pipelines.narrowRangeDepthFilterPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/unified-fluid/FilterNarrowRangeFluidDepth.comp",
        .readOnlyStorageTextureCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });

    pipelines.splatParticleDepthPipeline = acquireUnifiedFluidSplatParticleDepthPipeline(graphicsDevice);
    pipelines.splatParticleThicknessPipeline = acquireUnifiedFluidSplatParticleThicknessPipeline(graphicsDevice);

    pipelines.compositeNarrowRangeHdrPipeline =
        acquireUnifiedFluidCompositeNarrowRangePipeline(graphicsDevice, unifiedFluidHdrColorFormat);
    pipelines.compositeNarrowRangeSdrPipeline =
        acquireUnifiedFluidCompositeNarrowRangePipeline(graphicsDevice, pipelines.fallbackSdrColorFormat);
    pipelines.submergedCausticsHdrPipeline =
        acquireUnifiedFluidSubmergedCausticsPipeline(graphicsDevice, unifiedFluidHdrColorFormat);
    pipelines.submergedCausticsSdrPipeline =
        acquireUnifiedFluidSubmergedCausticsPipeline(graphicsDevice, pipelines.fallbackSdrColorFormat);
    pipelines.underwaterExtinctionHdrPipeline =
        acquireUnifiedFluidUnderwaterExtinctionPipeline(graphicsDevice, unifiedFluidHdrColorFormat);
    pipelines.underwaterExtinctionSdrPipeline =
        acquireUnifiedFluidUnderwaterExtinctionPipeline(graphicsDevice, pipelines.fallbackSdrColorFormat);
    pipelines.underwaterGodRaysHdrPipeline =
        acquireUnifiedFluidUnderwaterGodRaysPipeline(graphicsDevice, unifiedFluidHdrColorFormat);
    pipelines.underwaterGodRaysSdrPipeline =
        acquireUnifiedFluidUnderwaterGodRaysPipeline(graphicsDevice, pipelines.fallbackSdrColorFormat);
    return pipelines;
}

} // namespace derivean::render::unifiedFluid
