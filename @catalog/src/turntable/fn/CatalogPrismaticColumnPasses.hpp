#pragma once

#include "prismatic-meshlets/constant/PrismaticColumnMeshletConstants.hpp"
#include "prismatic-meshlets/fn/PrismaticColumnMeshletBufferResources.hpp"
#include "specimen/schema/CatalogSpecimenGeologicalUniforms.hpp"
#include "turntable/schema/CatalogPrismaticColumnsUniforms.hpp"
#include "turntable/schema/CatalogTurntableFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>

namespace derivean::catalog {

struct CatalogPrismaticColumnTargets {
    SDL_GPUTexture* visibilityPayloadTexture = nullptr;
    SDL_GPUTexture* visibilityDepthTexture = nullptr;
    SDL_GPUTexture* shadowDepthTexture = nullptr;
    std::uint32_t visibilityWidthPixels = 0U;
    std::uint32_t visibilityHeightPixels = 0U;
};

inline void releaseCatalogPrismaticColumnTargets(SDL_GPUDevice* gpuDevice,
                                                 CatalogPrismaticColumnTargets& targets) noexcept {
    if (gpuDevice != nullptr) {
        for (SDL_GPUTexture* texture :
             {targets.visibilityPayloadTexture, targets.visibilityDepthTexture, targets.shadowDepthTexture}) {
            if (texture != nullptr) {
                SDL_ReleaseGPUTexture(gpuDevice, texture);
            }
        }
    }
    targets = {};
}

[[nodiscard]] inline bool ensureCatalogPrismaticColumnTargets(SDL_GPUDevice* gpuDevice, std::uint32_t viewportWidth,
                                                              std::uint32_t viewportHeight,
                                                              CatalogPrismaticColumnTargets& targets) noexcept {
    if (gpuDevice == nullptr || viewportWidth == 0U || viewportHeight == 0U) {
        return false;
    }
    if (targets.shadowDepthTexture == nullptr) {
        SDL_GPUTextureCreateInfo shadowDescription{};
        shadowDescription.type = SDL_GPU_TEXTURETYPE_2D;
        shadowDescription.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
        shadowDescription.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
        shadowDescription.width = catalogPrismaticShadowMapResolution;
        shadowDescription.height = catalogPrismaticShadowMapResolution;
        shadowDescription.layer_count_or_depth = 1U;
        shadowDescription.num_levels = 1U;
        shadowDescription.sample_count = SDL_GPU_SAMPLECOUNT_1;
        targets.shadowDepthTexture = SDL_CreateGPUTexture(gpuDevice, &shadowDescription);
        if (targets.shadowDepthTexture == nullptr) {
            return false;
        }
    }

    if (targets.visibilityPayloadTexture != nullptr && targets.visibilityDepthTexture != nullptr &&
        targets.visibilityWidthPixels == viewportWidth && targets.visibilityHeightPixels == viewportHeight) {
        return true;
    }

    if (targets.visibilityPayloadTexture != nullptr || targets.visibilityDepthTexture != nullptr) {
        SDL_WaitForGPUIdle(gpuDevice);
        if (targets.visibilityPayloadTexture != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, targets.visibilityPayloadTexture);
            targets.visibilityPayloadTexture = nullptr;
        }
        if (targets.visibilityDepthTexture != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, targets.visibilityDepthTexture);
            targets.visibilityDepthTexture = nullptr;
        }
        targets.visibilityWidthPixels = 0U;
        targets.visibilityHeightPixels = 0U;
    }

    SDL_GPUTextureCreateInfo payloadDescription{};
    payloadDescription.type = SDL_GPU_TEXTURETYPE_2D;
    payloadDescription.format = SDL_GPU_TEXTUREFORMAT_R32G32_UINT;
    payloadDescription.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ;
    payloadDescription.width = viewportWidth;
    payloadDescription.height = viewportHeight;
    payloadDescription.layer_count_or_depth = 1U;
    payloadDescription.num_levels = 1U;
    payloadDescription.sample_count = SDL_GPU_SAMPLECOUNT_1;
    targets.visibilityPayloadTexture = SDL_CreateGPUTexture(gpuDevice, &payloadDescription);

    SDL_GPUTextureCreateInfo depthDescription{};
    depthDescription.type = SDL_GPU_TEXTURETYPE_2D;
    depthDescription.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthDescription.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    depthDescription.width = viewportWidth;
    depthDescription.height = viewportHeight;
    depthDescription.layer_count_or_depth = 1U;
    depthDescription.num_levels = 1U;
    depthDescription.sample_count = SDL_GPU_SAMPLECOUNT_1;
    targets.visibilityDepthTexture = SDL_CreateGPUTexture(gpuDevice, &depthDescription);

    if (targets.visibilityPayloadTexture == nullptr || targets.visibilityDepthTexture == nullptr) {
        if (targets.visibilityPayloadTexture != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, targets.visibilityPayloadTexture);
            targets.visibilityPayloadTexture = nullptr;
        }
        if (targets.visibilityDepthTexture != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, targets.visibilityDepthTexture);
            targets.visibilityDepthTexture = nullptr;
        }
        return false;
    }
    targets.visibilityWidthPixels = viewportWidth;
    targets.visibilityHeightPixels = viewportHeight;
    return true;
}

[[nodiscard]] inline bool recordCatalogPrismaticColumnBuildPass(
    SDL_GPUDevice* gpuDevice, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* buildColumnsPipeline,
    const terrain::prismaticMeshlets::PrismaticColumnMeshletBufferResources& buffers,
    const CatalogTurntableFrameUniforms& frameUniforms, const CatalogSpecimenGeologicalUniforms& geologicalUniforms,
    const CatalogPrismaticColumnsUniforms& prismaticUniforms) noexcept {
    if (!terrain::prismaticMeshlets::resetPrismaticColumnIndirectDrawCommand(gpuDevice, commandBuffer, buffers)) {
        return false;
    }
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
        {.buffer = buffers.verticesBuffer, .cycle = true},
        {.buffer = buffers.instancesBuffer, .cycle = true},
        {.buffer = buffers.indirectCommandBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* buildPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 3U);
    if (buildPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(buildPass, buildColumnsPipeline);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &geologicalUniforms, sizeof(geologicalUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &prismaticUniforms, sizeof(prismaticUniforms));
    const auto groupCountX = static_cast<std::uint32_t>((prismaticUniforms.cellGridOriginAndDimensions.z + 7) / 8);
    const auto groupCountY = static_cast<std::uint32_t>((prismaticUniforms.cellGridOriginAndDimensions.w + 7) / 8);
    SDL_DispatchGPUCompute(buildPass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(buildPass);
    return true;
}

[[nodiscard]] inline bool recordCatalogPrismaticColumnRasterAndResolvePasses(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUSampler* nearestClampSampler, SDL_GPUGraphicsPipeline* shadowPipeline,
    SDL_GPUGraphicsPipeline* visibilityPipeline, SDL_GPUComputePipeline* resolveColumnsPipeline,
    const terrain::prismaticMeshlets::PrismaticColumnMeshletBufferResources& buffers,
    const CatalogPrismaticColumnTargets& targets, SDL_GPUBuffer* geometrySampleBuffer,
    const CatalogTurntableFrameUniforms& frameUniforms, const CatalogSpecimenGeologicalUniforms& geologicalUniforms,
    const CatalogPrismaticColumnsUniforms& prismaticUniforms, std::uint32_t viewportWidth,
    std::uint32_t viewportHeight) noexcept {
    const SDL_GPUBufferBinding indexBinding{.buffer = buffers.staticIndexBuffer, .offset = 0U};

    // 1. Directional orthographic shadow map pass (2048x2048 D32_FLOAT) for crisp polygonal column & plinth shadows.
    SDL_GPUDepthStencilTargetInfo shadowDepthTarget{};
    shadowDepthTarget.texture = targets.shadowDepthTexture;
    shadowDepthTarget.clear_depth = 1.0f;
    shadowDepthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    shadowDepthTarget.store_op = SDL_GPU_STOREOP_STORE;
    shadowDepthTarget.stencil_load_op = SDL_GPU_LOADOP_DONT_CARE;
    shadowDepthTarget.stencil_store_op = SDL_GPU_STOREOP_DONT_CARE;
    SDL_GPURenderPass* shadowPass = SDL_BeginGPURenderPass(commandBuffer, nullptr, 0U, &shadowDepthTarget);
    if (shadowPass == nullptr) {
        return false;
    }
    const SDL_GPUViewport shadowViewport{0.0f,
                                         0.0f,
                                         static_cast<float>(catalogPrismaticShadowMapResolution),
                                         static_cast<float>(catalogPrismaticShadowMapResolution),
                                         0.0f,
                                         1.0f};
    SDL_SetGPUViewport(shadowPass, &shadowViewport);
    SDL_BindGPUGraphicsPipeline(shadowPass, shadowPipeline);
    SDL_BindGPUVertexStorageBuffers(shadowPass, 0U, &buffers.verticesBuffer, 1U);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &prismaticUniforms, sizeof(prismaticUniforms));
    SDL_BindGPUIndexBuffer(shadowPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_DrawGPUIndexedPrimitivesIndirect(shadowPass, buffers.indirectCommandBuffer, 0U, 1U);
    SDL_EndGPURenderPass(shadowPass);

    // 2. Hardware Reverse-Z Visibility Buffer pass (R32G32_UINT payload + D32_FLOAT depth).
    SDL_GPUColorTargetInfo payloadTarget{};
    payloadTarget.texture = targets.visibilityPayloadTexture;
    payloadTarget.clear_color = {0.0f, 0.0f, 0.0f, 0.0f};
    payloadTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    payloadTarget.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPUDepthStencilTargetInfo visibilityDepthTarget{};
    visibilityDepthTarget.texture = targets.visibilityDepthTexture;
    visibilityDepthTarget.clear_depth = 0.0f;
    visibilityDepthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    visibilityDepthTarget.store_op = SDL_GPU_STOREOP_STORE;
    visibilityDepthTarget.stencil_load_op = SDL_GPU_LOADOP_DONT_CARE;
    visibilityDepthTarget.stencil_store_op = SDL_GPU_STOREOP_DONT_CARE;
    SDL_GPURenderPass* visibilityPass =
        SDL_BeginGPURenderPass(commandBuffer, &payloadTarget, 1U, &visibilityDepthTarget);
    if (visibilityPass == nullptr) {
        return false;
    }
    const SDL_GPUViewport visibilityViewport{
        0.0f, 0.0f, static_cast<float>(viewportWidth), static_cast<float>(viewportHeight), 0.0f, 1.0f};
    SDL_SetGPUViewport(visibilityPass, &visibilityViewport);
    SDL_BindGPUGraphicsPipeline(visibilityPass, visibilityPipeline);
    SDL_BindGPUVertexStorageBuffers(visibilityPass, 0U, &buffers.verticesBuffer, 1U);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUVertexUniformData(commandBuffer, 1U, &prismaticUniforms, sizeof(prismaticUniforms));
    SDL_BindGPUIndexBuffer(visibilityPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_DrawGPUIndexedPrimitivesIndirect(visibilityPass, buffers.indirectCommandBuffer, 0U, 1U);
    SDL_EndGPURenderPass(visibilityPass);

    // 3. Write-only Unified Visibility + Analytical Plinth Resolve into CatalogTurntableGeometrySample for ONE Shade
    // pass.
    SDL_GPUStorageBufferReadWriteBinding resolveBinding{.buffer = geometrySampleBuffer, .cycle = true};
    SDL_GPUComputePass* resolvePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resolveBinding, 1U);
    if (resolvePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 2U> depthSamplers{{
        {.texture = targets.visibilityDepthTexture, .sampler = nearestClampSampler},
        {.texture = targets.shadowDepthTexture, .sampler = nearestClampSampler},
    }};
    const std::array<SDL_GPUBuffer*, 3U> readOnlyBuffers{buffers.verticesBuffer, buffers.staticIndexBuffer,
                                                         buffers.instancesBuffer};
    SDL_BindGPUComputePipeline(resolvePass, resolveColumnsPipeline);
    SDL_BindGPUComputeSamplers(resolvePass, 0U, depthSamplers.data(), 2U);
    SDL_BindGPUComputeStorageTextures(resolvePass, 0U, &targets.visibilityPayloadTexture, 1U);
    SDL_BindGPUComputeStorageBuffers(resolvePass, 0U, readOnlyBuffers.data(), 3U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &geologicalUniforms, sizeof(geologicalUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &prismaticUniforms, sizeof(prismaticUniforms));
    SDL_DispatchGPUCompute(resolvePass, (viewportWidth + 7U) / 8U, (viewportHeight + 7U) / 8U, 1U);
    SDL_EndGPUComputePass(resolvePass);
    return true;
}

} // namespace derivean::catalog
