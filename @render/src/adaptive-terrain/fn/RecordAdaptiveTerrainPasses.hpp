#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainPipelineSet.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainResources.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainSubdivideUniforms.hpp"
#include "device/fn/GpuCommandCounters.hpp"
#include "gpu-meshlets/fn/ExtractFrustumPlanes.hpp"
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
    const AdaptiveTerrainFrameSlot& frameSlot, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings, double planetRadiusMeters,
    float verticalFieldOfViewRadians, float observerAltitudeMeters) noexcept {
    // Use canonical 1080p reference height so macOS Retina / 4K displays keep exact bounded angular patch budgets.
    const float halfFieldOfViewTangent = std::max(std::tan(0.5f * std::max(verticalFieldOfViewRadians, 0.2f)), 0.1f);
    const float canonicalFocalLengthPixels =
        0.5f * adaptiveTerrainCanonicalReferenceHeightPixels / halfFieldOfViewTangent;

    AdaptiveTerrainSubdivideUniforms uniforms{};
    uniforms.frustumPlanes = gpuMeshlets::extractNormalizedFrustumPlanesZeroToOneDepth(surfaceUniforms.viewProjection);
    uniforms.eyeProjectedAndPlanetRadius = {
        surfaceUniforms.eyeMetersAndRadius.x,
        surfaceUniforms.eyeMetersAndRadius.y,
        surfaceUniforms.eyeMetersAndRadius.z,
        static_cast<float>(planetRadiusMeters),
    };
    uniforms.projectionAndErrorThresholds = {
        canonicalFocalLengthPixels,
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

    const SDL_GPUTextureSamplerBinding mesoBinding{
        .texture = liveMesoBindings.elevationDeltaMetersArray,
        .sampler = liveMesoBindings.linearClampSampler,
    };

    const auto makeWriteBinding = [](SDL_GPUBuffer* buffer) noexcept {
        return SDL_GPUStorageBufferReadWriteBinding{
            .buffer = buffer,
            .cycle = false,
            .padding1 = 0U,
            .padding2 = 0U,
            .padding3 = 0U,
        };
    };

    // Pass 0: Seed 8x8 root quadtree nodes into nodeQueueBufferA and reset counters.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
            makeWriteBinding(frameSlot.nodeQueueBufferA),
            makeWriteBinding(frameSlot.leafPatchNodesBuffer),
            makeWriteBinding(frameSlot.quadtreeCountersBuffer),
        }};
        SDL_GPUComputePass* seedPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(),
                                                               static_cast<std::uint32_t>(writeBindings.size()));
        if (seedPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(seedPass, pipelines.subdivideQuadtreePipeline);
        SDL_BindGPUComputeSamplers(seedPass, 0U, &mesoBinding, 1U);
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{{columnContextClipmapBuffer, frameSlot.nodeQueueBufferB}};
        SDL_BindGPUComputeStorageBuffers(seedPass, 0U, readBuffers.data(),
                                         static_cast<std::uint32_t>(readBuffers.size()));
        uniforms.passModeLevelAndLimits = {0U, 0U, adaptiveTerrainMaximumLevel, 0U};
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &liveMesoBindings.uniforms, sizeof(liveMesoBindings.uniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(seedPass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(seedPass);
    }

    // Altitude-aware maximum subdivision depth eliminates redundant sub-meter compute passes during high-altitude
    // flight while keeping low-to-mid flight silhouettes ultra-crisp.
    const std::uint32_t activeMaximumLevel =
        observerAltitudeMeters > 1200.0f
            ? 12U
            : (observerAltitudeMeters > 450.0f ? 13U
                                               : (observerAltitudeMeters > 120.0f ? 14U : adaptiveTerrainMaximumLevel));

    // Passes 1..activeMaximumLevel+1: Ping-pong GPU quadtree subdivision.
    for (std::uint32_t level = 0U; level <= activeMaximumLevel; ++level) {
        const bool readFromA = (level & 1U) == 0U;
        SDL_GPUBuffer* inputQueue = readFromA ? frameSlot.nodeQueueBufferA : frameSlot.nodeQueueBufferB;
        SDL_GPUBuffer* outputQueue = readFromA ? frameSlot.nodeQueueBufferB : frameSlot.nodeQueueBufferA;
        const std::uint32_t currentCapacity =
            (level == 0U) ? adaptiveTerrainRootNodeCount : adaptiveTerrainChildCapacityPerLevel[level - 1U];
        const std::uint32_t nextCapacity =
            (level < activeMaximumLevel) ? adaptiveTerrainChildCapacityPerLevel[level] : 0U;
        const std::uint32_t dispatchGroups = (currentCapacity + 63U) / 64U;

        const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
            makeWriteBinding(outputQueue),
            makeWriteBinding(frameSlot.leafPatchNodesBuffer),
            makeWriteBinding(frameSlot.quadtreeCountersBuffer),
        }};
        SDL_GPUComputePass* levelPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(),
                                                                static_cast<std::uint32_t>(writeBindings.size()));
        if (levelPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(levelPass, pipelines.subdivideQuadtreePipeline);
        SDL_BindGPUComputeSamplers(levelPass, 0U, &mesoBinding, 1U);
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{{columnContextClipmapBuffer, inputQueue}};
        SDL_BindGPUComputeStorageBuffers(levelPass, 0U, readBuffers.data(),
                                         static_cast<std::uint32_t>(readBuffers.size()));
        uniforms.projectionAndErrorThresholds.w = static_cast<float>(currentCapacity);
        uniforms.passModeLevelAndLimits = {1U, level, activeMaximumLevel, nextCapacity};
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &liveMesoBindings.uniforms, sizeof(liveMesoBindings.uniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(levelPass, dispatchGroups, 1U, 1U);
        SDL_EndGPUComputePass(levelPass);
    }

    // Finalize pass: clamp emitted leaf count and populate indirect compute dispatch {leafCount, 1, 1}.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
            makeWriteBinding(frameSlot.nodeQueueBufferA),
            makeWriteBinding(frameSlot.leafPatchNodesBuffer),
            makeWriteBinding(frameSlot.quadtreeCountersBuffer),
        }};
        SDL_GPUComputePass* finalizePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(),
                                                                   static_cast<std::uint32_t>(writeBindings.size()));
        if (finalizePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(finalizePass, pipelines.subdivideQuadtreePipeline);
        SDL_BindGPUComputeSamplers(finalizePass, 0U, &mesoBinding, 1U);
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{{columnContextClipmapBuffer, frameSlot.nodeQueueBufferB}};
        SDL_BindGPUComputeStorageBuffers(finalizePass, 0U, readBuffers.data(),
                                         static_cast<std::uint32_t>(readBuffers.size()));
        uniforms.passModeLevelAndLimits = {2U, 0U, activeMaximumLevel, 0U};
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &liveMesoBindings.uniforms, sizeof(liveMesoBindings.uniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(finalizePass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(finalizePass);
    }

    // Indirect vertex synthesis pass: builds 81 surface + 32 skirt vertices ONLY for emitted active leaf patches.
    {
        const SDL_GPUStorageBufferReadWriteBinding writeBinding = makeWriteBinding(frameSlot.patchVerticesBuffer);
        SDL_GPUComputePass* buildPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &writeBinding, 1U);
        if (buildPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(buildPass, pipelines.buildPatchVerticesPipeline);
        SDL_BindGPUComputeSamplers(buildPass, 0U, &mesoBinding, 1U);
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{{columnContextClipmapBuffer, frameSlot.leafPatchNodesBuffer}};
        SDL_BindGPUComputeStorageBuffers(buildPass, 0U, readBuffers.data(),
                                         static_cast<std::uint32_t>(readBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &liveMesoBindings.uniforms, sizeof(liveMesoBindings.uniforms));
        SDL_DispatchGPUComputeIndirect(buildPass, frameSlot.quadtreeCountersBuffer,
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
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &frameSlot.patchVerticesBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{staticPatchIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    device::drawGpuIndexedPrimitivesIndirect(renderPass, frameSlot.quadtreeCountersBuffer,
                                             adaptiveTerrainIndirectDrawByteOffset, 1U);
}

} // namespace derivean::render::adaptiveTerrain
