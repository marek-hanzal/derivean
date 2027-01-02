#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainHiZCullingInputs.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainPipelineSet.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainResources.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainSubdivideUniforms.hpp"
#include "device/fn/GpuCommandCounters.hpp"
#include "gpu-meshlets/fn/ExtractFrustumPlanes.hpp"
#include "gpu-meshlets/fn/RecordGpuTerrainMeshletPasses.hpp"
#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::adaptiveTerrain {

[[nodiscard]] inline bool recordAdaptiveTerrainSubdivideAndBuildPasses(
    SDL_GPUCommandBuffer* commandBuffer, const AdaptiveTerrainPipelineSet& pipelines,
    const AdaptiveTerrainFrameSlot& frameSlot, SDL_GPUBuffer* dummyIndirectDispatchBuffer,
    SDL_GPUTexture* fallbackHiZTexture, SDL_GPUSampler* nearestClampSampler,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
    SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings,
    const AdaptiveTerrainHiZCullingInputs& hiZCullingInputs, double planetRadiusMeters,
    float verticalFieldOfViewRadians, std::uint32_t viewportHeightPixels, float observerAltitudeMeters,
    bool& usedPreviousFrameHiZOut) noexcept {
    const float effectiveViewportHeightPixels =
        viewportHeightPixels > 0U
            ? std::clamp(static_cast<float>(viewportHeightPixels), adaptiveTerrainMinimumReferenceHeightPixels,
                         adaptiveTerrainMaximumReferenceHeightPixels)
            : adaptiveTerrainCanonicalReferenceHeightPixels;
    const float halfFieldOfViewTangent = std::max(std::tan(0.5f * std::max(verticalFieldOfViewRadians, 0.2f)), 0.1f);
    const float viewportFocalLengthPixels = 0.5f * effectiveViewportHeightPixels / halfFieldOfViewTangent;

    const bool enableHiZ = hiZCullingInputs.enabled && hiZCullingInputs.previousHiZPyramidTexture != nullptr &&
                           hiZCullingInputs.hiZWidthPixels > 0U && hiZCullingInputs.hiZHeightPixels > 0U &&
                           hiZCullingInputs.hiZMipCount > 0U;
    usedPreviousFrameHiZOut = enableHiZ;

    const glm::vec3 currentEyeProjectedMeters{surfaceUniforms.eyeMetersAndRadius};
    const glm::vec3 hiZEyeDeltaMeters =
        enableHiZ ? (currentEyeProjectedMeters - hiZCullingInputs.previousEyeProjectedMeters) : glm::vec3(0.0f);

    AdaptiveTerrainSubdivideUniforms uniforms{};
    uniforms.frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection);
    uniforms.hiZViewProjection = enableHiZ ? hiZCullingInputs.previousViewProjection : surfaceUniforms.viewProjection;
    uniforms.eyeProjectedAndPlanetRadius = {
        surfaceUniforms.eyeMetersAndRadius.x,
        surfaceUniforms.eyeMetersAndRadius.y,
        surfaceUniforms.eyeMetersAndRadius.z,
        static_cast<float>(planetRadiusMeters),
    };
    uniforms.projectionAndErrorThresholds = {
        viewportFocalLengthPixels,
        adaptiveTerrainTargetPatchPixels,
        adaptiveTerrainShadowCasterKeepRadiusMeters,
        0.0f,
    };
    uniforms.observerChartAndAltitude = {
        gridUniforms.observerChartAndElapsedSeconds.x,
        gridUniforms.observerChartAndElapsedSeconds.z,
        observerAltitudeMeters,
        0.0f,
    };
    uniforms.hiZEyeDeltaAndNearPlaneMeters = {
        hiZEyeDeltaMeters.x,
        hiZEyeDeltaMeters.y,
        hiZEyeDeltaMeters.z,
        std::max(hiZCullingInputs.nearPlaneMeters, 0.02f),
    };
    uniforms.hiZViewportOriginAndScaleNormalized =
        enableHiZ ? gpuMeshlets::computeHiZViewportNormalizedOriginAndScale(hiZCullingInputs.previousViewport,
                                                                            hiZCullingInputs.hiZWidthPixels,
                                                                            hiZCullingInputs.hiZHeightPixels)
                  : glm::vec4{0.0f, 0.0f, 1.0f, 1.0f};
    uniforms.hiZDimensionsAndEnabled = {
        std::max(hiZCullingInputs.hiZWidthPixels, 1U),
        std::max(hiZCullingInputs.hiZHeightPixels, 1U),
        std::max(hiZCullingInputs.hiZMipCount, 1U),
        enableHiZ ? 1U : 0U,
    };
    uniforms.hiZGuardBandAndMotionMargin = {
        std::max(hiZCullingInputs.guardBandPixels, 0.0f),
        std::max(hiZCullingInputs.verticalMotionMarginMeters, 0.0f),
        1.0e-4f,
        0.0f,
    };

    const std::array<SDL_GPUTextureSamplerBinding, 2U> evaluateSamplers{{
        {.texture = liveMesoBindings.elevationDeltaMetersArray, .sampler = liveMesoBindings.linearClampSampler},
        {.texture = enableHiZ ? hiZCullingInputs.previousHiZPyramidTexture : fallbackHiZTexture,
         .sampler = nearestClampSampler},
    }};
    const SDL_GPUTextureSamplerBinding mesoBinding = evaluateSamplers[0U];

    const auto makeWriteBinding = [](SDL_GPUBuffer* buffer) noexcept {
        return SDL_GPUStorageBufferReadWriteBinding{.buffer = buffer, .cycle = false};
    };

    // Pass 0: Seed 8x8 root quadtree nodes into nodeQueueBufferA, reset counters, and initialize indirect dispatches.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> writeBindings{{
            makeWriteBinding(frameSlot.nodeQueueBufferA),
            makeWriteBinding(frameSlot.leafPatchNodesBuffer),
            makeWriteBinding(frameSlot.quadtreeCountersBuffer),
            makeWriteBinding(frameSlot.indirectDispatchBufferEven),
            makeWriteBinding(frameSlot.indirectDispatchBufferOdd),
        }};
        SDL_GPUComputePass* seedPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(),
                                                               static_cast<std::uint32_t>(writeBindings.size()));
        if (seedPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(seedPass, pipelines.compactQuadtreeLevelPipeline);
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{{frameSlot.nodeQueueBufferB, frameSlot.nodeDecisionsBuffer}};
        SDL_BindGPUComputeStorageBuffers(seedPass, 0U, readBuffers.data(),
                                         static_cast<std::uint32_t>(readBuffers.size()));
        uniforms.passModeLevelAndLimits = {0U, 0U, adaptiveTerrainMaximumLevel, 0U};
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(seedPass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(seedPass);
    }

    // Pure SSE + geometric-error subdivision with zero altitude staircase cap so silhouettes never jump at fixed
    // heights.
    constexpr std::uint32_t activeMaximumLevel = adaptiveTerrainMaximumLevel;

    // Per-level 100% GPU-driven indirect evaluate -> indirect prefix-sum compact/scatter ping-pong (zero atomics).
    for (std::uint32_t level = 0U; level <= activeMaximumLevel; ++level) {
        const bool evenLevel = (level & 1U) == 0U;
        SDL_GPUBuffer* inputQueue = evenLevel ? frameSlot.nodeQueueBufferA : frameSlot.nodeQueueBufferB;
        SDL_GPUBuffer* outputQueue = evenLevel ? frameSlot.nodeQueueBufferB : frameSlot.nodeQueueBufferA;
        SDL_GPUBuffer* inputIndirectBuffer =
            evenLevel ? frameSlot.indirectDispatchBufferEven : frameSlot.indirectDispatchBufferOdd;
        SDL_GPUBuffer* outputIndirectBuffer =
            evenLevel ? frameSlot.indirectDispatchBufferOdd : frameSlot.indirectDispatchBufferEven;
        const std::uint32_t paritySlotByteOffset = (level >> 1U) * adaptiveTerrainIndirectDispatchSlotByteStride;
        const std::uint32_t currentCapacity =
            (level == 0U) ? adaptiveTerrainRootNodeCount : adaptiveTerrainChildCapacityPerLevel[level - 1U];
        const std::uint32_t nextCapacity =
            (level < activeMaximumLevel) ? adaptiveTerrainChildCapacityPerLevel[level] : 0U;
        uniforms.projectionAndErrorThresholds.w = static_cast<float>(currentCapacity);
        uniforms.passModeLevelAndLimits = {1U, level, activeMaximumLevel, nextCapacity};

        {
            const SDL_GPUStorageBufferReadWriteBinding decisionWriteBinding =
                makeWriteBinding(frameSlot.nodeDecisionsBuffer);
            SDL_GPUComputePass* evaluatePass =
                SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &decisionWriteBinding, 1U);
            if (evaluatePass == nullptr) {
                return false;
            }
            SDL_BindGPUComputePipeline(evaluatePass, pipelines.subdivideQuadtreePipeline);
            SDL_BindGPUComputeSamplers(evaluatePass, 0U, evaluateSamplers.data(),
                                       static_cast<std::uint32_t>(evaluateSamplers.size()));
            const std::array<SDL_GPUBuffer*, 3U> readBuffers{{
                columnContextClipmapBuffer,
                inputQueue,
                frameSlot.quadtreeCountersBuffer,
            }};
            SDL_BindGPUComputeStorageBuffers(evaluatePass, 0U, readBuffers.data(),
                                             static_cast<std::uint32_t>(readBuffers.size()));
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
            SDL_PushGPUComputeUniformData(commandBuffer, 1U, &liveMesoBindings.uniforms,
                                          sizeof(liveMesoBindings.uniforms));
            SDL_PushGPUComputeUniformData(commandBuffer, 2U, &uniforms, sizeof(uniforms));
            device::dispatchGpuComputeIndirect(evaluatePass, inputIndirectBuffer, paritySlotByteOffset);
            SDL_EndGPUComputePass(evaluatePass);
        }

        {
            const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> writeBindings{{
                makeWriteBinding(outputQueue),
                makeWriteBinding(frameSlot.leafPatchNodesBuffer),
                makeWriteBinding(frameSlot.quadtreeCountersBuffer),
                makeWriteBinding(outputIndirectBuffer),
                makeWriteBinding(dummyIndirectDispatchBuffer),
            }};
            SDL_GPUComputePass* compactPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(),
                                                                      static_cast<std::uint32_t>(writeBindings.size()));
            if (compactPass == nullptr) {
                return false;
            }
            SDL_BindGPUComputePipeline(compactPass, pipelines.compactQuadtreeLevelPipeline);
            const std::array<SDL_GPUBuffer*, 2U> readBuffers{{inputQueue, frameSlot.nodeDecisionsBuffer}};
            SDL_BindGPUComputeStorageBuffers(compactPass, 0U, readBuffers.data(),
                                             static_cast<std::uint32_t>(readBuffers.size()));
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
            device::dispatchGpuComputeIndirect(compactPass, inputIndirectBuffer,
                                               paritySlotByteOffset +
                                                   adaptiveTerrainIndirectCompactCommandByteOffsetInSlot);
            SDL_EndGPUComputePass(compactPass);
        }
    }

    // Indirect vertex synthesis pass: builds 81 compact 8-byte quantized surface vertices + 32-byte quantization
    // bounds ONLY for emitted active leaf patches (skirts decode virtually in vertex/resolve shaders).
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> writeBindings{{
            makeWriteBinding(frameSlot.patchVerticesBuffer),
            makeWriteBinding(frameSlot.patchQuantizationBoundsBuffer),
        }};
        SDL_GPUComputePass* buildPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(),
                                                                static_cast<std::uint32_t>(writeBindings.size()));
        if (buildPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(buildPass, pipelines.buildPatchVerticesPipeline);
        SDL_BindGPUComputeSamplers(buildPass, 0U, &mesoBinding, 1U);
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{{
            columnContextClipmapBuffer,
            frameSlot.leafPatchNodesBuffer,
        }};
        SDL_BindGPUComputeStorageBuffers(buildPass, 0U, readBuffers.data(),
                                         static_cast<std::uint32_t>(readBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &liveMesoBindings.uniforms, sizeof(liveMesoBindings.uniforms));
        device::dispatchGpuComputeIndirect(buildPass, frameSlot.quadtreeCountersBuffer,
                                           adaptiveTerrainIndirectDispatchByteOffset);
        SDL_EndGPUComputePass(buildPass);
    }
    return true;
}

inline void recordAdaptiveTerrainIndirectDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                              SDL_GPUGraphicsPipeline* pipeline,
                                              const AdaptiveTerrainFrameSlot& frameSlot,
                                              SDL_GPUBuffer* staticPatchIndexBuffer,
                                              const world::PlanetSurfaceUniforms& uniforms) noexcept {
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    const std::array<SDL_GPUBuffer*, 3U> vertexBuffers{frameSlot.patchVerticesBuffer,
                                                       frameSlot.patchQuantizationBoundsBuffer,
                                                       frameSlot.hardwareVisibleLeafIndicesBuffer};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(),
                                    static_cast<std::uint32_t>(vertexBuffers.size()));
    const SDL_GPUBufferBinding indexBinding{staticPatchIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    device::drawGpuIndexedPrimitivesIndirect(renderPass, frameSlot.rasterQueueIndirectCommandsBuffer,
                                             adaptiveTerrainRasterQueueHardwareDrawByteOffset, 1U);
}

} // namespace derivean::render::adaptiveTerrain
