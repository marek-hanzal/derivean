#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/InternalThreeBandLiveOverlayOverlap.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"
#include "three-band-terrain/fn/UploadThreeBandGpuBuffers.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <span>
#include <thread>

namespace derivean::render::world::detail {

[[nodiscard]] inline bool isBandCRingDriftExceeded(glm::dvec2 observerChartMeters,
                                                   glm::dvec2 ringCenterMeters) noexcept {
    return std::max(std::abs(observerChartMeters.x - ringCenterMeters.x),
                    std::abs(observerChartMeters.y - ringCenterMeters.y)) > bandCMaximumRingReanchorDriftMeters;
}

[[nodiscard]] inline glm::dvec3 normalizeSolarDirectionChartUnit(
    const PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    const glm::dvec3 rawDirection{static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.x),
                                  static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.y),
                                  static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.z)};
    const double squaredLength = glm::dot(rawDirection, rawDirection);
    return squaredLength > 1.0e-8 ? (rawDirection / std::sqrt(squaredLength)) : glm::dvec3{0.0, 1.0, 0.0};
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief snapshotImmutableSurfaceReliefForAsyncBuild(
    const engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    engine::surfaceExplorer::SurfaceRelief snapshot{};
    snapshot.planetaryCells = relief.planetaryCells;
    snapshot.liveBolideCraters = relief.liveBolideCraters;
    snapshot.liveSeismicEdits = relief.liveSeismicEdits;
    snapshot.sourceRunIdentity = relief.sourceRunIdentity;
    snapshot.sourceMatterRevision = relief.sourceMatterRevision;
    snapshot.baseRevision = relief.baseRevision;
    snapshot.revision = relief.revision;
    return snapshot;
}

[[nodiscard]] inline bool matchesHorizonOverlaySafeIdentity(
    const ThreeBandFrameIdentity& candidateIdentity, const ThreeBandFrameIdentity& targetIdentity,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 centerOriginChartMeters, bool bakedWithIncandescentLiveBolide,
    bool bakedWithIncandescentLiveSeismic) noexcept {
    if (candidateIdentity == targetIdentity) {
        return true;
    }
    return candidateIdentity.matchesBasePlanetaryIdentity(targetIdentity) &&
           !doesBandCAnnulusOverlapChangedThreeBandLiveOverlay(
               candidateIdentity, targetIdentity, explorer, relief, planetRadiusMeters, centerOriginChartMeters,
               bakedWithIncandescentLiveBolide, bakedWithIncandescentLiveSeismic);
}

inline void releaseHorizonEnvelopeGpuBuffers(SDL_GPUDevice* device, SDL_GPUBuffer*& vertexStorageBuffer,
                                             SDL_GPUBuffer*& indexBuffer,
                                             SDL_GPUTransferBuffer*& uploadTransferBuffer) noexcept {
    if (device != nullptr) {
        if (vertexStorageBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, vertexStorageBuffer);
        }
        if (indexBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, indexBuffer);
        }
        if (uploadTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, uploadTransferBuffer);
        }
    }
    vertexStorageBuffer = indexBuffer = nullptr;
    uploadTransferBuffer = nullptr;
}

template <typename AsyncJobType>
[[nodiscard]] inline std::unique_ptr<AsyncJobType> launchAsyncHorizonEnvelopeBuildJob(
    const ThreeBandFrameIdentity& targetIdentity, glm::dvec2 targetCenterMeters, double targetInnerHalfExtentMeters,
    double targetOuterHalfExtentMeters, glm::dvec3 normalizedSolar,
    const ThreeBandIncandescentOverlayFlags& incandescentFlags,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters) {
    auto job = std::make_unique<AsyncJobType>();
    job->identity = targetIdentity;
    job->centerOriginChartMeters = targetCenterMeters;
    job->innerHalfExtentMeters = targetInnerHalfExtentMeters;
    job->outerHalfExtentMeters = targetOuterHalfExtentMeters;
    job->solarDirectionChartUnit = normalizedSolar;
    job->bakedWithIncandescentLiveBolide = incandescentFlags.hasIncandescentLiveBolide;
    job->bakedWithIncandescentLiveSeismic = incandescentFlags.hasIncandescentLiveSeismic;
    const auto reliefSnapshot = snapshotImmutableSurfaceReliefForAsyncBuild(relief);
    const auto explorerSnapshot = explorer;
    AsyncJobType* rawJob = job.get();
    job->workerThread =
        std::jthread([rawJob, explorerSnapshot, reliefSnapshot, planetRadiusMeters, targetCenterMeters,
                      targetInnerHalfExtentMeters, targetOuterHalfExtentMeters, normalizedSolar]() {
            core::WorkQueue backgroundQueue(2U);
            rawJob->payload = buildBandCHorizonRingGeometry(explorerSnapshot, reliefSnapshot, planetRadiusMeters,
                                                            targetCenterMeters, normalizedSolar, &backgroundQueue,
                                                            targetInnerHalfExtentMeters, targetOuterHalfExtentMeters);
            rawJob->completed.store(true, std::memory_order_release);
        });
    return job;
}

[[nodiscard]] inline bool uploadHorizonEnvelopeRingPayloadBuffers(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, const BuiltBandCHorizonRingPayload& payload,
    bool vertexBufferOnly, SDL_GPUBuffer*& vertexStorageBuffer, std::uint32_t& vertexCapacityBytes,
    SDL_GPUBuffer*& indexBuffer, std::uint32_t& indexCapacityBytes, SDL_GPUTransferBuffer*& uploadTransferBuffer,
    std::uint32_t& uploadTransferCapacityBytes, std::size_t& uploadedBytesOut,
    double* recordedUploadMillisecondsOut) noexcept {
    const auto uploadStarted = std::chrono::steady_clock::now();
    const auto vertexBytes = std::as_bytes(std::span<const HorizonRingGpuVertex>{payload.vertices});
    const auto indexBytes = (!vertexBufferOnly || indexBuffer == nullptr)
                                ? std::as_bytes(std::span<const std::uint32_t>{payload.triangleIndices})
                                : std::span<const std::byte>{};
    const std::array<GpuBufferUploadSlice, 2U> uploadSlices{{
        {SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, vertexBytes, &vertexStorageBuffer, &vertexCapacityBytes},
        {SDL_GPU_BUFFERUSAGE_INDEX, indexBytes, &indexBuffer, &indexCapacityBytes},
    }};
    if (!ensureAndUploadGpuBufferBatch(device, commandBuffer, uploadSlices, uploadTransferBuffer,
                                       uploadTransferCapacityBytes)) {
        return false;
    }
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
    uploadedBytesOut = vertexBytes.size() + indexBytes.size();
    return true;
}

inline void issueHorizonEnvelopeDepthPrepassDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                                 SDL_GPUGraphicsPipeline* prepassPipeline,
                                                 SDL_GPUBuffer* vertexStorageBuffer, SDL_GPUBuffer* indexBuffer,
                                                 std::uint32_t indexCount,
                                                 const PlanetSurfaceUniforms& passUniforms) noexcept {
    if (prepassPipeline == nullptr || vertexStorageBuffer == nullptr || indexBuffer == nullptr || indexCount < 3U) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, prepassPipeline);
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    SDL_DrawGPUIndexedPrimitives(renderPass, indexCount, 1U, 0U, 0, 0U);
}

inline void issueHorizonEnvelopeOpaqueDraw(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                           SDL_GPUGraphicsPipeline* pipeline, SDL_GPUBuffer* vertexStorageBuffer,
                                           SDL_GPUBuffer* indexBuffer, std::uint32_t indexCount,
                                           const PlanetSurfaceUniforms& surfaceUniforms,
                                           const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                           const MagmaCrustShaderUniforms& magmaCrustUniforms,
                                           const SurfaceLightingClipmap* surfaceClipmap,
                                           const VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                           const AtmosphereLookupTextures* atmosphereLookupTextures) noexcept {
    if (pipeline == nullptr || vertexStorageBuffer == nullptr || indexBuffer == nullptr || indexCount < 3U) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    }
    const AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_DrawGPUIndexedPrimitives(renderPass, indexCount, 1U, 0U, 0, 0U);
}

} // namespace derivean::render::world::detail
