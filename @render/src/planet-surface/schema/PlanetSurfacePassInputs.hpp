#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::engine::surfaceExplorer {
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::render {
namespace archetypeFluid {
class TileFluidRenderer;
}

namespace device {
class GraphicsDevice;
}

namespace world {

class AtmosphereLookupTextures;
class BreaklineMeshletRenderer;
class CascadeShadowRenderer;
class DynamicSurfaceVoxelRenderer;
class HdrBloomPostProcess;
class HorizonEnvelopeRenderer;
class OceanWaveFieldTextures;
class PlanetSurfaceSkyRenderer;
struct PlanetSurfaceDrawOptions;
struct PlanetSurfacePreparedFrame;
class ScreenSpaceAmbientOcclusion;
class SpaceSkyTextures;
class SurfaceDetailTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
class VolumetricPlumeRenderer;
class VolumetricTerrainRenderer;

// Non-owning frame inputs required to record the unified three-band terrain, per-tile fluid, sky, voxel, plume, and
// HDR bloom passes.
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
    const SurfaceDetailTextures* surfaceDetailTextures = nullptr;
    const DynamicSurfaceVoxelRenderer* dynamicVoxelRenderer = nullptr;
    const VolumetricTerrainRenderer* volumetricTerrainRenderer = nullptr;
    const BreaklineMeshletRenderer* breaklineMeshletRenderer = nullptr;
    const HorizonEnvelopeRenderer* horizonEnvelopeRenderer = nullptr;
    archetypeFluid::TileFluidRenderer* tileFluidRenderer = nullptr;
    const VolumetricPlumeRenderer* volumetricPlumeRenderer = nullptr;
    CascadeShadowRenderer* cascadeShadowRenderer = nullptr;
    ScreenSpaceAmbientOcclusion* screenSpaceOcclusion = nullptr;
    HdrBloomPostProcess* hdrBloomPostProcess = nullptr;
    const PlanetSurfacePreparedFrame* preparedFrame = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const PlanetSurfaceDrawOptions* drawOptions = nullptr;
};

} // namespace world
} // namespace derivean::render
