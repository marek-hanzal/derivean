#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "planet-surface/fn/SurfaceChunkRevisionHelpers.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainRenderer.hpp"

namespace derivean::render::world {

bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs, bool& staticUploadRequiredOut,
                                       bool& dynamicUploadRequiredOut, std::size_t& uploadedGeometryBytesOut) {
    uploadedGeometryBytesOut = 0U;
    staticUploadRequiredOut = dynamicUploadRequiredOut = false;

    PlanetSurfaceUploadState& uploadState = *inputs.uploadState;
    SurfaceGeometryGpuBuffer& staticGeometryBuffer = *inputs.staticGeometryBuffer;
    SurfaceGeometryGpuBuffer& dynamicGeometryBuffer = *inputs.dynamicGeometryBuffer;
    VolumetricTerrainRenderer& volumetricTerrainRenderer = *inputs.volumetricTerrainRenderer;
    DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer = *inputs.dynamicVoxelRenderer;
    VolumetricPlumeRenderer& volumetricPlumeRenderer = *inputs.volumetricPlumeRenderer;

    if (!volumetricTerrainRenderer.prepareAndUploadFrame(
            inputs.commandBuffer, inputs.volumetricCandidateChunks, inputs.staticFallbackAncestors, *inputs.explorer,
            inputs.relief, inputs.radiusMeters, *inputs.surfaceUniforms, inputs.workQueue,
            inputs.allowProgressiveChunkStreaming, inputs.landingGeneration)) {
        return false;
    }
    buildStaticOpaqueRoofSuppressionMask(inputs.resolvedStaticEntries,
                                         volumetricTerrainRenderer.coveredStaticChunkKeys(),
                                         uploadState.staticOpaqueRoofSuppressionMask);
    buildStaticOpaqueRoofSuppressionMask(inputs.resolvedDynamicEntries,
                                         volumetricTerrainRenderer.coveredStaticChunkKeys(),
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
        dynamicVoxelRenderer.finishSubmission(false);
    };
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
    uploadedGeometryBytesOut += volumetricTerrainRenderer.lastUploadedGeometryBytes();
    return true;
}

} // namespace derivean::render::world
