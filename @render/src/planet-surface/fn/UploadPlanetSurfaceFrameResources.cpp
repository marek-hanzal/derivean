#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "planet-surface/constant/SurfaceUploadBudgetConstants.hpp"
#include "planet-surface/fn/SurfaceChunkRevisionHelpers.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainRenderer.hpp"
#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"
#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"

#include <algorithm>
#include <chrono>

namespace derivean::render::world {

bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs, bool& staticUploadRequiredOut,
                                       bool& dynamicUploadRequiredOut, std::size_t& uploadedGeometryBytesOut,
                                       double* uploadedGpuMillisecondsOut) {
    uploadedGeometryBytesOut = 0U;
    staticUploadRequiredOut = dynamicUploadRequiredOut = false;
    if (uploadedGpuMillisecondsOut != nullptr) {
        *uploadedGpuMillisecondsOut = 0.0;
    }

    PlanetSurfaceUploadState& uploadState = *inputs.uploadState;
    SurfaceGeometryGpuBuffer& staticGeometryBuffer = *inputs.staticGeometryBuffer;
    SurfaceGeometryGpuBuffer& dynamicGeometryBuffer = *inputs.dynamicGeometryBuffer;
    VolumetricTerrainRenderer& volumetricTerrainRenderer = *inputs.volumetricTerrainRenderer;
    BreaklineMeshletRenderer* const breaklineMeshletRenderer = inputs.breaklineMeshletRenderer;
    HorizonEnvelopeRenderer* const horizonEnvelopeRenderer = inputs.horizonEnvelopeRenderer;
    DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer = *inputs.dynamicVoxelRenderer;
    VolumetricPlumeRenderer& volumetricPlumeRenderer = *inputs.volumetricPlumeRenderer;

    double accumulatedGpuUploadMilliseconds = 0.0;
    const bool enforceProgressiveUploadBudget = inputs.allowProgressiveChunkStreaming;
    const double threeBandBudgetCeilingMilliseconds =
        (inputs.staticTransitionsUpdated || inputs.dynamicChanged || !uploadState.hasUploadedStaticBuffer)
            ? std::max(0.0, maximumProgressiveSurfaceGpuUploadMilliseconds -
                                progressiveStaticSurfaceUploadReserveMilliseconds)
            : maximumProgressiveSurfaceGpuUploadMilliseconds;
    const auto computeRemainingThreeBandBudgetMilliseconds = [&]() noexcept {
        if (!enforceProgressiveUploadBudget) {
            return -1.0;
        }
        return std::max(0.0, threeBandBudgetCeilingMilliseconds - accumulatedGpuUploadMilliseconds);
    };

    if (!volumetricTerrainRenderer.prepareAndUploadFrame(
            inputs.commandBuffer, inputs.volumetricCandidateChunks, inputs.staticFallbackAncestors, *inputs.explorer,
            inputs.relief, inputs.radiusMeters, *inputs.surfaceUniforms, inputs.workQueue,
            inputs.allowProgressiveChunkStreaming, inputs.landingGeneration,
            computeRemainingThreeBandBudgetMilliseconds(), &accumulatedGpuUploadMilliseconds)) {
        return false;
    }
    if (horizonEnvelopeRenderer != nullptr &&
        !horizonEnvelopeRenderer->prepareAndUploadFrame(
            inputs.commandBuffer, inputs.staticChunks, *inputs.explorer, inputs.relief, inputs.radiusMeters,
            *inputs.surfaceUniforms, inputs.workQueue, inputs.allowProgressiveChunkStreaming, inputs.landingGeneration,
            computeRemainingThreeBandBudgetMilliseconds(), &accumulatedGpuUploadMilliseconds)) {
        volumetricTerrainRenderer.finishSubmission(false);
        return false;
    }
    const CoveredThreeBandStaticChunkSet emptyCoveredSet{};
    if (breaklineMeshletRenderer != nullptr &&
        !breaklineMeshletRenderer->prepareAndUploadFrame(
            inputs.commandBuffer, inputs.staticChunks, inputs.staticFallbackAncestors,
            volumetricTerrainRenderer.coveredStaticChunkKeys(),
            horizonEnvelopeRenderer != nullptr ? horizonEnvelopeRenderer->coveredStaticChunkKeys() : emptyCoveredSet,
            horizonEnvelopeRenderer != nullptr ? horizonEnvelopeRenderer->activeRingCenterMeters() : glm::dvec2{0.0},
            horizonEnvelopeRenderer != nullptr && horizonEnvelopeRenderer->hasDrawableRing(), *inputs.explorer,
            inputs.relief, inputs.radiusMeters, inputs.workQueue, inputs.allowProgressiveChunkStreaming,
            inputs.landingGeneration, computeRemainingThreeBandBudgetMilliseconds(),
            &accumulatedGpuUploadMilliseconds)) {
        volumetricTerrainRenderer.finishSubmission(false);
        if (horizonEnvelopeRenderer != nullptr) {
            horizonEnvelopeRenderer->finishSubmission(false);
        }
        return false;
    }

    CoveredThreeBandStaticChunkSet combinedCoveredStaticChunks;
    combinedCoveredStaticChunks.reserve(
        volumetricTerrainRenderer.coveredStaticChunkKeys().size() +
        (breaklineMeshletRenderer != nullptr ? breaklineMeshletRenderer->coveredStaticChunkKeys().size() : 0U) +
        (horizonEnvelopeRenderer != nullptr ? horizonEnvelopeRenderer->coveredStaticChunkKeys().size() : 0U));
    combinedCoveredStaticChunks.insert(volumetricTerrainRenderer.coveredStaticChunkKeys().begin(),
                                       volumetricTerrainRenderer.coveredStaticChunkKeys().end());
    if (breaklineMeshletRenderer != nullptr) {
        combinedCoveredStaticChunks.insert(breaklineMeshletRenderer->coveredStaticChunkKeys().begin(),
                                           breaklineMeshletRenderer->coveredStaticChunkKeys().end());
    }
    if (horizonEnvelopeRenderer != nullptr) {
        combinedCoveredStaticChunks.insert(horizonEnvelopeRenderer->coveredStaticChunkKeys().begin(),
                                           horizonEnvelopeRenderer->coveredStaticChunkKeys().end());
    }

    buildStaticOpaqueRoofSuppressionMask(inputs.resolvedStaticEntries, combinedCoveredStaticChunks,
                                         uploadState.staticOpaqueRoofSuppressionMask);
    buildStaticOpaqueRoofSuppressionMask(inputs.resolvedDynamicEntries, combinedCoveredStaticChunks,
                                         uploadState.dynamicOpaqueRoofSuppressionMask);
    evaluateSurfaceGeometryUploadRequirements(
        inputs.resolvedStaticEntries, inputs.resolvedDynamicEntries, inputs.staticTransitionsUpdated,
        inputs.dynamicChanged, inputs.currentStaticEpoch, uploadState.lastUploadedStaticEpoch,
        uploadState.hasUploadedStaticBuffer, uploadState.hasUploadedDynamicBuffer, uploadState.hasPendingDynamicUpload,
        dynamicGeometryBuffer.drawCounts, uploadState.lastUploadedStaticEntrySignatures,
        uploadState.lastUploadedDynamicEntrySignatures, staticUploadRequiredOut, dynamicUploadRequiredOut,
        uploadState.staticOpaqueRoofSuppressionMask, uploadState.dynamicOpaqueRoofSuppressionMask);
    if (staticUploadRequiredOut) {
        uploadState.hasUploadedStaticBuffer = uploadState.hasPendingStaticUpload = false;
    }
    if (dynamicUploadRequiredOut) {
        uploadState.hasUploadedDynamicBuffer = uploadState.hasPendingDynamicUpload = false;
    }

    const auto rollbackUploadedGeometry = [&]() noexcept {
        if (staticUploadRequiredOut) {
            finishSurfaceGeometryGpuBufferSubmission(staticGeometryBuffer, false);
        }
        if (dynamicUploadRequiredOut) {
            finishSurfaceGeometryGpuBufferSubmission(dynamicGeometryBuffer, false);
        }
        volumetricTerrainRenderer.finishSubmission(false);
        if (breaklineMeshletRenderer != nullptr) {
            breaklineMeshletRenderer->finishSubmission(false);
        }
        if (horizonEnvelopeRenderer != nullptr) {
            horizonEnvelopeRenderer->finishSubmission(false);
        }
        dynamicVoxelRenderer.finishSubmission(false);
    };
    const auto surfaceBufferUploadStarted = std::chrono::steady_clock::now();
    if (staticUploadRequiredOut) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(inputs.device, inputs.commandBuffer, staticGeometryBuffer,
                                                  inputs.resolvedStaticEntries, uploadedBytes,
                                                  uploadState.staticOpaqueRoofSuppressionMask)) {
            rollbackUploadedGeometry();
            return false;
        }
        uploadedGeometryBytesOut += uploadedBytes;
    }
    if (dynamicUploadRequiredOut) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(inputs.device, inputs.commandBuffer, dynamicGeometryBuffer,
                                                  inputs.resolvedDynamicEntries, uploadedBytes,
                                                  uploadState.dynamicOpaqueRoofSuppressionMask)) {
            rollbackUploadedGeometry();
            return false;
        }
        uploadedGeometryBytesOut += uploadedBytes;
    }
    if (!dynamicVoxelRenderer.uploadInstances(inputs.commandBuffer, *inputs.explorer, *inputs.explorerView,
                                              inputs.radiusMeters, inputs.drawOptions->dynamicVoxels) ||
        !volumetricPlumeRenderer.uploadInstances(inputs.commandBuffer, *inputs.explorer, *inputs.explorerView,
                                                 inputs.radiusMeters, inputs.drawOptions->volumetricPlumes)) {
        rollbackUploadedGeometry();
        return false;
    }
    if (staticUploadRequiredOut || dynamicUploadRequiredOut || !inputs.drawOptions->dynamicVoxels.empty() ||
        !inputs.drawOptions->volumetricPlumes.empty()) {
        accumulatedGpuUploadMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - surfaceBufferUploadStarted)
                .count();
    }
    if (uploadedGpuMillisecondsOut != nullptr) {
        *uploadedGpuMillisecondsOut = accumulatedGpuUploadMilliseconds;
    }
    uploadedGeometryBytesOut += volumetricTerrainRenderer.lastUploadedGeometryBytes();
    if (breaklineMeshletRenderer != nullptr) {
        uploadedGeometryBytesOut += breaklineMeshletRenderer->lastUploadedGeometryBytes();
    }
    if (horizonEnvelopeRenderer != nullptr) {
        uploadedGeometryBytesOut += horizonEnvelopeRenderer->lastUploadedGeometryBytes();
    }
    return true;
}

} // namespace derivean::render::world
