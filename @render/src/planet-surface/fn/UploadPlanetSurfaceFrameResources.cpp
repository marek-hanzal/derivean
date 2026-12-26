#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/RockFormationRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "surface-clutter/service/SurfaceClutterRenderer.hpp"

namespace derivean::render::world {

bool uploadPlanetSurfaceFrameResources(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, bool staticUploadRequired, bool dynamicUploadRequired,
    SurfaceGeometryGpuBuffer& staticGeometryBuffer, SurfaceGeometryGpuBuffer& dynamicGeometryBuffer,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedStaticEntries,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries,
    RockFormationRenderer& rockFormationRenderer, SurfaceClutterRenderer& surfaceClutterRenderer,
    DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer, VolumetricPlumeRenderer& volumetricPlumeRenderer,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    double radiusMeters, float aspectRatio, const engine::surfaceExplorer::SurfaceRelief* relief,
    core::WorkQueue* workQueue, const PlanetSurfaceDrawOptions& options, std::size_t& uploadedGeometryBytesOut) {
    uploadedGeometryBytesOut = 0U;
    const auto rollbackUploadedGeometry = [&]() noexcept {
        if (staticUploadRequired) {
            finishSurfaceGeometryGpuBufferSubmission(staticGeometryBuffer, false);
        }
        if (dynamicUploadRequired) {
            finishSurfaceGeometryGpuBufferSubmission(dynamicGeometryBuffer, false);
        }
        rockFormationRenderer.finishSubmission(false);
        surfaceClutterRenderer.finishSubmission(false);
        dynamicVoxelRenderer.finishSubmission(false);
    };
    if (staticUploadRequired) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(device, commandBuffer, staticGeometryBuffer, resolvedStaticEntries,
                                                  uploadedBytes)) {
            rollbackUploadedGeometry();
            return false;
        }
        uploadedGeometryBytesOut += uploadedBytes;
    }
    if (dynamicUploadRequired) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(device, commandBuffer, dynamicGeometryBuffer, resolvedDynamicEntries,
                                                  uploadedBytes)) {
            rollbackUploadedGeometry();
            return false;
        }
        uploadedGeometryBytesOut += uploadedBytes;
    }
    if (!rockFormationRenderer.prepareAndUpload(commandBuffer, explorer, view, radiusMeters, aspectRatio, relief,
                                                workQueue, options.allowProgressiveChunkStreaming,
                                                uploadedGeometryBytesOut)) {
        rollbackUploadedGeometry();
        return false;
    }
    if (options.surfaceClutterVisible) {
        if (!surfaceClutterRenderer.prepareAndUpload(commandBuffer, explorer, view, radiusMeters, relief, workQueue,
                                                     options.allowProgressiveChunkStreaming,
                                                     uploadedGeometryBytesOut)) {
            rollbackUploadedGeometry();
            return false;
        }
    } else {
        surfaceClutterRenderer.clearActiveDraws();
    }
    if (!dynamicVoxelRenderer.uploadInstances(commandBuffer, explorer, view, radiusMeters, options.dynamicVoxels) ||
        !volumetricPlumeRenderer.uploadInstances(commandBuffer, explorer, view, radiusMeters,
                                                 options.volumetricPlumes)) {
        rollbackUploadedGeometry();
        return false;
    }
    return true;
}

} // namespace derivean::render::world
