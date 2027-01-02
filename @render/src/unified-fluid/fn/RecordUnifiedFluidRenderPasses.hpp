// Cohesion note (373 lines): encodes #730 submerged refractive caustics, Layer C Truong & Yuksel narrow-range fluid
// splatting/filtering/compositing, and #730 underwater Beer-Lambert extinction & volumetric god-rays render passes.
#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "unified-fluid/constant/UnifiedFluidConstants.hpp"
#include "unified-fluid/fn/AcquireUnifiedFluidPipelines.hpp"
#include "unified-fluid/schema/UnifiedFluidNarrowRangeUniforms.hpp"
#include "unified-fluid/schema/UnifiedFluidPassInputs.hpp"
#include "unified-fluid/schema/UnifiedFluidResources.hpp"
#include "unified-fluid/schema/UnifiedFluidSamplingUniforms.hpp"
#include "unified-fluid/schema/UnifiedFluidSubmergedOpticsUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::render::unifiedFluid::detail {

inline void applyOptionalViewportAndScissor(SDL_GPURenderPass* renderPass,
                                            const std::optional<SDL_Rect>& viewport) noexcept {
    if (viewport && viewport->w > 0 && viewport->h > 0) {
        const SDL_Rect& rectangle = *viewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(rectangle.x),
                                          static_cast<float>(rectangle.y),
                                          static_cast<float>(rectangle.w),
                                          static_cast<float>(rectangle.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &rectangle);
    }
}

inline void pushSubmergedOpticsFragmentUniformsAndDraw(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPURenderPass* renderPass,
    const world::PlanetSurfaceUniforms* surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms,
    const UnifiedFluidSubmergedOpticsUniforms& opticsUniforms,
    const UnifiedFluidSamplingUniforms& samplingUniforms) noexcept {
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, surfaceUniforms, sizeof(*surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, cameraFrameUniforms, sizeof(*cameraFrameUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &opticsUniforms, sizeof(opticsUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &samplingUniforms, sizeof(samplingUniforms));
    device::drawGpuPrimitives(renderPass, 3U, 1U, 0U, 0U);
}

[[nodiscard]] inline bool recordSubmergedCausticsRenderPass(
    const device::GraphicsDevice& graphicsDevice, const UnifiedFluidPipelineSet& pipelines,
    const UnifiedFluidResources& resources, SDL_GPUSampler* linearClampSampler,
    SDL_GPUTexture* activeShallowWaterStateTexture, SDL_GPUTexture* activeWaveletFieldTexture,
    SDL_GPUBuffer* sparseSdfGridStateBuffer, const UnifiedFluidSamplingUniforms& samplingUniforms,
    const UnifiedFluidSubmergedOpticsUniforms& opticsUniforms,
    const UnifiedFluidSubmergedCausticsPassInputs& inputs) noexcept {
    const SDL_GPUTextureFormat resolvedFormat =
        inputs.colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? inputs.colorTargetFormat
            : (inputs.useLinearHdrPipeline ? unifiedFluidHdrColorFormat : pipelines.fallbackSdrColorFormat);
    SDL_GPUGraphicsPipeline* pipeline =
        (inputs.useLinearHdrPipeline && resolvedFormat == unifiedFluidHdrColorFormat)
            ? pipelines.submergedCausticsHdrPipeline
            : ((!inputs.useLinearHdrPipeline && resolvedFormat == pipelines.fallbackSdrColorFormat)
                   ? pipelines.submergedCausticsSdrPipeline
                   : acquireUnifiedFluidSubmergedCausticsPipeline(graphicsDevice, resolvedFormat));
    if (pipeline == nullptr || sparseSdfGridStateBuffer == nullptr) {
        return false;
    }

    const SDL_GPUColorTargetInfo colorTarget{
        .texture = inputs.activeSceneColorTarget,
        .load_op = SDL_GPU_LOADOP_LOAD,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(inputs.commandBuffer, &colorTarget, 1U, nullptr);
    if (renderPass == nullptr) {
        return false;
    }
    applyOptionalViewportAndScissor(renderPass, inputs.activeSceneViewport);
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    inputs.surfaceClipmap->bind(renderPass);
    inputs.oceanWaveFieldTextures->bind(renderPass, 3U);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> fluidSamplers{{
        {activeWaveletFieldTexture != nullptr ? activeWaveletFieldTexture : resources.fallbackHalfFourTexture2d,
         linearClampSampler},
        {activeShallowWaterStateTexture != nullptr ? activeShallowWaterStateTexture
                                                   : resources.fallbackFloatFourTexture2d,
         linearClampSampler},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, 5U, fluidSamplers.data(), static_cast<std::uint32_t>(fluidSamplers.size()));
    const std::array<SDL_GPUBuffer*, 4U> storageBuffers{
        inputs.visibilityDepthBuffer,
        inputs.resolvedSurfaceBuffer,
        inputs.columnContextClipmapBuffer,
        sparseSdfGridStateBuffer,
    };
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, storageBuffers.data(),
                                      static_cast<std::uint32_t>(storageBuffers.size()));
    pushSubmergedOpticsFragmentUniformsAndDraw(inputs.commandBuffer, renderPass, inputs.surfaceUniforms,
                                               inputs.cameraFrameUniforms, opticsUniforms, samplingUniforms);
    SDL_EndGPURenderPass(renderPass);
    return true;
}

[[nodiscard]] inline bool recordNarrowRangeSurfaceReconstructionPasses(
    const device::GraphicsDevice& graphicsDevice, const UnifiedFluidPipelineSet& pipelines,
    const UnifiedFluidResources& resources, SDL_GPUSampler* linearClampSampler,
    const UnifiedFluidNarrowRangePassInputs& inputs) noexcept {
    const SDL_GPUTextureFormat resolvedFormat =
        inputs.colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? inputs.colorTargetFormat
            : (inputs.useLinearHdrPipeline ? unifiedFluidHdrColorFormat : pipelines.fallbackSdrColorFormat);
    SDL_GPUGraphicsPipeline* compositePipeline =
        (inputs.useLinearHdrPipeline && resolvedFormat == unifiedFluidHdrColorFormat)
            ? pipelines.compositeNarrowRangeHdrPipeline
            : ((!inputs.useLinearHdrPipeline && resolvedFormat == pipelines.fallbackSdrColorFormat)
                   ? pipelines.compositeNarrowRangeSdrPipeline
                   : acquireUnifiedFluidCompositeNarrowRangePipeline(graphicsDevice, resolvedFormat));
    if (compositePipeline == nullptr) {
        return false;
    }

    const std::array<SDL_GPUBuffer*, 2U> vertexBuffers{
        resources.activeParticleIndicesBuffer,
        resources.particlePoolBuffer,
    };

    const bool hasCustomViewport =
        inputs.activeSceneViewport && inputs.activeSceneViewport->w > 0 && inputs.activeSceneViewport->h > 0;
    const float tangentHalfFieldOfViewVertical = std::tan(0.5f * std::max(inputs.verticalFieldOfViewRadians, 0.2f));
    const float tangentHalfFieldOfViewHorizontal = tangentHalfFieldOfViewVertical * std::max(inputs.aspectRatio, 0.2f);
    UnifiedFluidNarrowRangeUniforms filterUniforms{
        .viewportOriginAndInverseTargetSize =
            {
                hasCustomViewport ? static_cast<float>(inputs.activeSceneViewport->x) : 0.0f,
                hasCustomViewport ? static_cast<float>(inputs.activeSceneViewport->y) : 0.0f,
                1.0f / static_cast<float>(inputs.backingWidthPixels),
                1.0f / static_cast<float>(inputs.backingHeightPixels),
            },
        .projectionNearFarAndFlags =
            {
                inputs.nearPlaneMeters,
                inputs.farPlaneMeters,
                inputs.useLinearHdrPipeline ? 1.0f : 0.0f,
                inputs.opaqueSceneColorCopyTexture != nullptr ? 1.0f : 0.0f,
            },
        .filterKernelParameters =
            {
                static_cast<float>(unifiedFluidDefaultFilterRadiusPixels),
                unifiedFluidDefaultFilterSpatialSigmaPixels,
                unifiedFluidDefaultNarrowRangeThresholdMeters,
                unifiedFluidDefaultParticleVisualRadiusMeters,
            },
        .filterDirectionAndTangentHalfFieldOfView = {1.0f, 0.0f, tangentHalfFieldOfViewHorizontal,
                                                     tangentHalfFieldOfViewVertical},
        .targetAndViewportDimensions =
            {
                inputs.backingWidthPixels,
                inputs.backingHeightPixels,
                hasCustomViewport ? static_cast<std::uint32_t>(inputs.activeSceneViewport->w)
                                  : inputs.backingWidthPixels,
                hasCustomViewport ? static_cast<std::uint32_t>(inputs.activeSceneViewport->h)
                                  : inputs.backingHeightPixels,
            },
    };

    // Pass C1a: Splat camera-facing analytic sphere impostors -> frontmost linear depth + material attributes
    // (depth-tested against opaque VisBuffer depth so particles never X-ray through solid terrain).
    {
        const std::array<SDL_GPUColorTargetInfo, 2U> colorTargets{{
            {.texture = resources.narrowRangeRawLinearDepthTexture,
             .clear_color = {0.0f, 0.0f, 0.0f, 0.0f},
             .load_op = SDL_GPU_LOADOP_CLEAR,
             .store_op = SDL_GPU_STOREOP_STORE},
            {.texture = resources.narrowRangeParticleMaterialTexture,
             .clear_color = {0.0f, 0.0f, 0.0f, 0.0f},
             .load_op = SDL_GPU_LOADOP_CLEAR,
             .store_op = SDL_GPU_STOREOP_STORE},
        }};
        const SDL_GPUDepthStencilTargetInfo depthTarget{
            .texture = resources.narrowRangeDepthStencilTexture,
            .clear_depth = 0.0f,
            .load_op = SDL_GPU_LOADOP_CLEAR,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(
            inputs.commandBuffer, colorTargets.data(), static_cast<std::uint32_t>(colorTargets.size()), &depthTarget);
        if (renderPass == nullptr) {
            return false;
        }
        applyOptionalViewportAndScissor(renderPass, inputs.activeSceneViewport);
        SDL_BindGPUGraphicsPipeline(renderPass, pipelines.splatParticleDepthPipeline);
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(),
                                        static_cast<std::uint32_t>(vertexBuffers.size()));
        SDL_GPUBuffer* const occlusionDepthBuffer = inputs.visibilityDepthBuffer != nullptr
                                                        ? inputs.visibilityDepthBuffer
                                                        : resources.activeParticleIndicesBuffer;
        SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &occlusionDepthBuffer, 1U);
        UnifiedFluidNarrowRangeUniforms splatDepthUniforms = filterUniforms;
        splatDepthUniforms.projectionNearFarAndFlags.w = inputs.visibilityDepthBuffer != nullptr ? 1.0f : 0.0f;
        SDL_PushGPUVertexUniformData(inputs.commandBuffer, 0U, inputs.surfaceUniforms, sizeof(*inputs.surfaceUniforms));
        SDL_PushGPUVertexUniformData(inputs.commandBuffer, 1U, inputs.cameraFrameUniforms,
                                     sizeof(*inputs.cameraFrameUniforms));
        SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 0U, &splatDepthUniforms, sizeof(splatDepthUniforms));
        device::drawGpuPrimitivesIndirect(renderPass, resources.simulationCountersAndIndirectDrawBuffer, 0U, 1U);
        SDL_EndGPURenderPass(renderPass);
    }

    // Pass C1b: Additive spherical chord thickness splat (depth-tested against opaque scene depth).
    {
        const SDL_GPUColorTargetInfo thicknessTarget{
            .texture = resources.narrowRangeParticleThicknessTexture,
            .clear_color = {0.0f, 0.0f, 0.0f, 0.0f},
            .load_op = SDL_GPU_LOADOP_CLEAR,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        const SDL_GPUDepthStencilTargetInfo depthTarget{
            .texture =
                inputs.sceneDepthTarget != nullptr ? inputs.sceneDepthTarget : resources.narrowRangeDepthStencilTexture,
            .load_op = SDL_GPU_LOADOP_LOAD,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        SDL_GPURenderPass* renderPass =
            SDL_BeginGPURenderPass(inputs.commandBuffer, &thicknessTarget, 1U, &depthTarget);
        if (renderPass == nullptr) {
            return false;
        }
        applyOptionalViewportAndScissor(renderPass, inputs.activeSceneViewport);
        SDL_BindGPUGraphicsPipeline(renderPass, pipelines.splatParticleThicknessPipeline);
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(),
                                        static_cast<std::uint32_t>(vertexBuffers.size()));
        SDL_PushGPUVertexUniformData(inputs.commandBuffer, 0U, inputs.surfaceUniforms, sizeof(*inputs.surfaceUniforms));
        SDL_PushGPUVertexUniformData(inputs.commandBuffer, 1U, inputs.cameraFrameUniforms,
                                     sizeof(*inputs.cameraFrameUniforms));
        device::drawGpuPrimitivesIndirect(renderPass, resources.simulationCountersAndIndirectDrawBuffer, 0U, 1U);
        SDL_EndGPURenderPass(renderPass);
    }

    // Pass C2 & C3: 2-pass separable Narrow-Range Bilateral Depth Filter (Truong & Yuksel 2018).
    const std::uint32_t filterGroupsX = (inputs.backingWidthPixels + 7U) / 8U;
    const std::uint32_t filterGroupsY = (inputs.backingHeightPixels + 7U) / 8U;

    // Horizontal pass.
    {
        const SDL_GPUStorageTextureReadWriteBinding writeHorizontal{
            .texture = resources.narrowRangeHorizontalDepthTexture, .cycle = false};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(inputs.commandBuffer, &writeHorizontal, 1U, nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.narrowRangeDepthFilterPipeline);
        SDL_BindGPUComputeStorageTextures(pass, 0U, &resources.narrowRangeRawLinearDepthTexture, 1U);
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &filterUniforms, sizeof(filterUniforms));
        SDL_DispatchGPUCompute(pass, filterGroupsX, filterGroupsY, 1U);
        SDL_EndGPUComputePass(pass);
    }

    // Vertical pass.
    filterUniforms.filterDirectionAndTangentHalfFieldOfView.x = 0.0f;
    filterUniforms.filterDirectionAndTangentHalfFieldOfView.y = 1.0f;
    {
        const SDL_GPUStorageTextureReadWriteBinding writeVertical{.texture = resources.narrowRangeFilteredDepthTexture,
                                                                  .cycle = false};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(inputs.commandBuffer, &writeVertical, 1U, nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.narrowRangeDepthFilterPipeline);
        SDL_BindGPUComputeStorageTextures(pass, 0U, &resources.narrowRangeHorizontalDepthTexture, 1U);
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &filterUniforms, sizeof(filterUniforms));
        SDL_DispatchGPUCompute(pass, filterGroupsX, filterGroupsY, 1U);
        SDL_EndGPUComputePass(pass);
    }

    // Pass C4: Seamless narrow-range surface shading & composite onto activeSceneColorTarget.
    {
        const SDL_GPUColorTargetInfo colorTarget{
            .texture = inputs.activeSceneColorTarget,
            .load_op = SDL_GPU_LOADOP_LOAD,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(inputs.commandBuffer, &colorTarget, 1U, nullptr);
        if (renderPass == nullptr) {
            return false;
        }
        applyOptionalViewportAndScissor(renderPass, inputs.activeSceneViewport);
        SDL_BindGPUGraphicsPipeline(renderPass, compositePipeline);
        const std::array<SDL_GPUTextureSamplerBinding, 4U> samplers{{
            {resources.narrowRangeFilteredDepthTexture, linearClampSampler},
            {resources.narrowRangeParticleMaterialTexture, linearClampSampler},
            {resources.narrowRangeParticleThicknessTexture, linearClampSampler},
            {inputs.opaqueSceneColorCopyTexture != nullptr ? inputs.opaqueSceneColorCopyTexture
                                                           : resources.fallbackHalfFourTexture2d,
             linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 0U, samplers.data(), static_cast<std::uint32_t>(samplers.size()));
        SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 0U, inputs.surfaceUniforms,
                                       sizeof(*inputs.surfaceUniforms));
        SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 1U, inputs.cameraFrameUniforms,
                                       sizeof(*inputs.cameraFrameUniforms));
        SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 2U, &filterUniforms, sizeof(filterUniforms));
        device::drawGpuPrimitives(renderPass, 3U, 1U, 0U, 0U);
        SDL_EndGPURenderPass(renderPass);
    }
    return true;
}

[[nodiscard]] inline bool recordUnderwaterGodRaysAndExtinctionPasses(
    const device::GraphicsDevice& graphicsDevice, const UnifiedFluidPipelineSet& pipelines,
    const UnifiedFluidResources& resources, SDL_GPUSampler* linearClampSampler,
    SDL_GPUTexture* activeWaveletFieldTexture, const UnifiedFluidSamplingUniforms& samplingUniforms,
    const UnifiedFluidSubmergedOpticsUniforms& opticsUniforms,
    const UnifiedFluidUnderwaterGodRaysPassInputs& inputs) noexcept {
    const SDL_GPUTextureFormat resolvedFormat =
        inputs.colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? inputs.colorTargetFormat
            : (inputs.useLinearHdrPipeline ? unifiedFluidHdrColorFormat : pipelines.fallbackSdrColorFormat);
    SDL_GPUGraphicsPipeline* extinctionPipeline =
        (inputs.useLinearHdrPipeline && resolvedFormat == unifiedFluidHdrColorFormat)
            ? pipelines.underwaterExtinctionHdrPipeline
            : ((!inputs.useLinearHdrPipeline && resolvedFormat == pipelines.fallbackSdrColorFormat)
                   ? pipelines.underwaterExtinctionSdrPipeline
                   : acquireUnifiedFluidUnderwaterExtinctionPipeline(graphicsDevice, resolvedFormat));
    SDL_GPUGraphicsPipeline* godRaysPipeline =
        (inputs.useLinearHdrPipeline && resolvedFormat == unifiedFluidHdrColorFormat)
            ? pipelines.underwaterGodRaysHdrPipeline
            : ((!inputs.useLinearHdrPipeline && resolvedFormat == pipelines.fallbackSdrColorFormat)
                   ? pipelines.underwaterGodRaysSdrPipeline
                   : acquireUnifiedFluidUnderwaterGodRaysPipeline(graphicsDevice, resolvedFormat));
    if (extinctionPipeline == nullptr || godRaysPipeline == nullptr) {
        return false;
    }

    const SDL_GPUColorTargetInfo colorTarget{
        .texture = inputs.activeSceneColorTarget,
        .load_op = SDL_GPU_LOADOP_LOAD,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(inputs.commandBuffer, &colorTarget, 1U, nullptr);
    if (renderPass == nullptr) {
        return false;
    }
    applyOptionalViewportAndScissor(renderPass, inputs.activeSceneViewport);

    // Subpass 1: Exact per-channel RGB Beer-Lambert underwater spectral extinction.
    SDL_BindGPUGraphicsPipeline(renderPass, extinctionPipeline);
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &inputs.visibilityDepthBuffer, 1U);
    SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 0U, inputs.cameraFrameUniforms,
                                   sizeof(*inputs.cameraFrameUniforms));
    SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 1U, &opticsUniforms, sizeof(opticsUniforms));
    device::drawGpuPrimitives(renderPass, 3U, 1U, 0U, 0U);

    // Subpass 2: Additive 16-step underwater volumetric god-rays + volume backscatter.
    SDL_BindGPUGraphicsPipeline(renderPass, godRaysPipeline);
    inputs.surfaceClipmap->bind(renderPass);
    inputs.oceanWaveFieldTextures->bind(renderPass, 3U);
    const SDL_GPUTextureSamplerBinding waveletSampler{
        activeWaveletFieldTexture != nullptr ? activeWaveletFieldTexture : resources.fallbackHalfFourTexture2d,
        linearClampSampler,
    };
    SDL_BindGPUFragmentSamplers(renderPass, 5U, &waveletSampler, 1U);
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &inputs.visibilityDepthBuffer, 1U);
    pushSubmergedOpticsFragmentUniformsAndDraw(inputs.commandBuffer, renderPass, inputs.surfaceUniforms,
                                               inputs.cameraFrameUniforms, opticsUniforms, samplingUniforms);

    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::render::unifiedFluid::detail
