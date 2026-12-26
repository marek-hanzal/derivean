#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"

namespace derivean::render::world {

bool uploadPlanetSurfaceFrameResources(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, bool staticUploadRequired, bool dynamicUploadRequired,
    SurfaceGeometryGpuBuffer& staticGeometryBuffer, SurfaceGeometryGpuBuffer& dynamicGeometryBuffer,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedStaticEntries,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries,
    DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer, VolumetricPlumeRenderer& volumetricPlumeRenderer,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    double radiusMeters, const PlanetSurfaceDrawOptions& options, std::size_t& uploadedGeometryBytesOut) {
    uploadedGeometryBytesOut = 0U;
    const auto rollbackUploadedGeometry = [&]() noexcept {
        if (staticUploadRequired) {
            finishSurfaceGeometryGpuBufferSubmission(staticGeometryBuffer, false);
        }
        if (dynamicUploadRequired) {
            finishSurfaceGeometryGpuBufferSubmission(dynamicGeometryBuffer, false);
        }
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
    if (!dynamicVoxelRenderer.uploadInstances(commandBuffer, explorer, view, radiusMeters, options.dynamicVoxels) ||
        !volumetricPlumeRenderer.uploadInstances(commandBuffer, explorer, view, radiusMeters,
                                                 options.volumetricPlumes)) {
        rollbackUploadedGeometry();
        return false;
    }
    return true;
}

} // namespace derivean::render::world
