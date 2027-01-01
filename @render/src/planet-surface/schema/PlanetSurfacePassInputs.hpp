#pragma once

#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::engine::surfaceExplorer {
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace gpuFluid {
class GpuFluidRenderer;
}

namespace adaptiveTerrain {
class AdaptiveTerrainRenderer;
}

namespace gpuMeshlets {
class GpuTerrainMeshletRenderer;
}

namespace gpuSurfels {
class GpuSurfelRenderer;
}

namespace prismaticMeshlets {
class PrismaticColumnMeshletRenderer;
}

namespace proceduralPbrCache {
class ProceduralPbrTextureCache;
}

namespace sdfGlobalIllumination {
class SdfGlobalIlluminationRenderer;
}

namespace sparseSdf {
class SparseSignedDistanceRenderer;
}

namespace temporalAntialiasing {
class TemporalAntialiasingRenderer;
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

// Non-owning frame inputs required to record GPU-driven terrain meshlets, Band A Sparse SDF, Band A 3D Surfels,
// GPU fluid, sky, dynamic voxels, volumetric plumes, Hi-Z occlusion, deferred shading, and HDR bloom passes.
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
    adaptiveTerrain::AdaptiveTerrainRenderer* adaptiveTerrainRenderer = nullptr;
    gpuMeshlets::GpuTerrainMeshletRenderer* gpuTerrainMeshletRenderer = nullptr;
    prismaticMeshlets::PrismaticColumnMeshletRenderer* prismaticColumnMeshletRenderer = nullptr;
    gpuFluid::GpuFluidRenderer* gpuFluidRenderer = nullptr;
    gpuSurfels::GpuSurfelRenderer* gpuSurfelRenderer = nullptr;
    sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer = nullptr;
    terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoTilePoolBindings{};
    const proceduralPbrCache::ProceduralPbrTextureCache* proceduralPbrTextureCache = nullptr;
    sdfGlobalIllumination::SdfGlobalIlluminationRenderer* sdfGlobalIlluminationRenderer = nullptr;
    const VolumetricPlumeRenderer* volumetricPlumeRenderer = nullptr;
    CascadeShadowRenderer* cascadeShadowRenderer = nullptr;
    ScreenSpaceAmbientOcclusion* screenSpaceOcclusion = nullptr;
    visibilityBuffer::VisibilityBufferRenderer* visibilityBufferRenderer = nullptr;
    temporalAntialiasing::TemporalAntialiasingRenderer* temporalAntialiasingRenderer = nullptr;
    HdrBloomPostProcess* hdrBloomPostProcess = nullptr;
    const PlanetSurfacePreparedFrame* preparedFrame = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const PlanetSurfaceDrawOptions* drawOptions = nullptr;
};

} // namespace world
} // namespace derivean::render
