#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::engine::surfaceExplorer {
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace sparseSdf {
class SparseSignedDistanceRenderer;
}

namespace terrainTileManager {
class TerrainTileManager;
}

namespace visibilityBuffer {
class VisibilityBufferRenderer;
}

namespace world {

class AtmosphereLookupTextures;
class CascadeShadowRenderer;
class DynamicSurfaceVoxelRenderer;
class HdrBloomPostProcess;
class OceanWaveFieldTextures;
class PlanetSurfaceSkyRenderer;
struct PlanetSurfaceDrawOptions;
struct PlanetSurfacePreparedFrame;
class ScreenSpaceAmbientOcclusion;
class SpaceSkyTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
class VolumetricPlumeRenderer;

// Non-owning frame inputs required to record the unified CDLOD terrain, companion fluid, sky, voxel, plume, and HDR
// bloom passes.
struct PlanetSurfacePassInputs {
    const device::GraphicsDevice* graphicsDevice = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* colorTarget = nullptr;
    SDL_GPUTexture* depthTarget = nullptr;
    SDL_GPUTextureFormat swapchainFormat = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    PlanetSurfaceSkyRenderer* skyRenderer = nullptr;
    const SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const SpaceSkyTextures* skyTextures = nullptr;
    const VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr;
    const OceanWaveFieldTextures* oceanWaveFieldTextures = nullptr;
    AtmosphereLookupTextures* atmosphereLookupTextures = nullptr;
    const DynamicSurfaceVoxelRenderer* dynamicVoxelRenderer = nullptr;
    terrainTileManager::TerrainTileManager* terrainTileManager = nullptr;
    sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer = nullptr;
    const VolumetricPlumeRenderer* volumetricPlumeRenderer = nullptr;
    CascadeShadowRenderer* cascadeShadowRenderer = nullptr;
    ScreenSpaceAmbientOcclusion* screenSpaceOcclusion = nullptr;
    visibilityBuffer::VisibilityBufferRenderer* visibilityBufferRenderer = nullptr;
    HdrBloomPostProcess* hdrBloomPostProcess = nullptr;
    const PlanetSurfacePreparedFrame* preparedFrame = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const PlanetSurfaceDrawOptions* drawOptions = nullptr;
};

} // namespace world
} // namespace derivean::render
