#pragma once

#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::render {
namespace auroraAirglow {
class AuroraAirglowRenderer;
}

namespace device {
class GraphicsDevice;
}

namespace contactShadows {
class ContactShadowsRenderer;
}

namespace epipolarGodRays {
class EpipolarGodRaysRenderer;
}

namespace filmicPostProcess {
class FilmicPostProcess;
}

namespace gpuFluid {
class GpuFluidRenderer;
}

namespace unifiedFluid {
class UnifiedFluidPipelineRenderer;
}

namespace adaptiveTerrain {
class AdaptiveTerrainRenderer;
}

namespace gpuSurfels {
class GpuSurfelRenderer;
}

namespace horizonPanorama {
class HorizonPanoramaRenderer;
}

namespace prismaticMeshlets {
class PrismaticColumnMeshletRenderer;
}

namespace proceduralPbrCache {
class ProceduralPbrTextureCache;
}

namespace radianceCascades {
class RadianceCascadesRenderer;
}

namespace renderGraph {
class TransientGpuResourcePool;
}

namespace sparseSdf {
class SparseSignedDistanceRenderer;
}

namespace temporalSuperResolution {
class TemporalSuperResolutionPass;
}

namespace terrainBounce {
class TerrainBounceRadianceMap;
}

namespace virtualShadowMaps {
class VirtualShadowMapRenderer;
}

namespace virtualTerrainTexturing {
class VirtualTerrainTexturingRenderer;
}

namespace visibilityBitmaskOcclusion {
class VisibilityBitmaskOcclusionRenderer;
}

namespace visibilityBuffer {
class VisibilityBufferRenderer;
}

namespace volumetricClouds {
class VolumetricCloudAdvectionGrid;
}

namespace volumetricFog {
class VolumetricFogRenderer;
}

namespace volumetricShadows {
class VolumetricShadowMapRenderer;
}

namespace world {

class AtmosphereLookupTextures;
class DynamicSurfaceVoxelRenderer;
class OceanWaveFieldTextures;
class PlanetSurfaceSkyRenderer;
struct PlanetSurfaceDrawOptions;
struct PlanetSurfaceFrameTargetPlan;
struct PlanetSurfacePreparedFrame;
class SpaceSkyTextures;
class SurfaceLightingClipmap;
class VolumetricCloudNoiseTextures;
class VolumetricPlumeRenderer;

// Non-owning frame inputs required to record GPU-driven terrain meshlets, Band A Sparse SDF, Band A 3D Surfels,
// GPU fluid, sky, dynamic voxels, volumetric plumes, Hi-Z occlusion, contact shadows, deferred shading, and filmic
// post-processing passes.
struct PlanetSurfacePassInputs {
    const device::GraphicsDevice* graphicsDevice = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* colorTarget = nullptr;
    SDL_GPUTexture* depthTarget = nullptr;
    SDL_GPUTextureFormat destinationColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    PlanetSurfaceSkyRenderer* skyRenderer = nullptr;
    auroraAirglow::AuroraAirglowRenderer* auroraAirglowRenderer = nullptr;
    horizonPanorama::HorizonPanoramaRenderer* horizonPanoramaRenderer = nullptr;
    const SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const SpaceSkyTextures* skyTextures = nullptr;
    const VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr;
    const OceanWaveFieldTextures* oceanWaveFieldTextures = nullptr;
    AtmosphereLookupTextures* atmosphereLookupTextures = nullptr;
    terrainBounce::TerrainBounceRadianceMap* terrainBounceRadianceMap = nullptr;
    volumetricClouds::VolumetricCloudAdvectionGrid* volumetricCloudAdvectionGrid = nullptr;
    volumetricShadows::VolumetricShadowMapRenderer* volumetricShadowMapRenderer = nullptr;
    const DynamicSurfaceVoxelRenderer* dynamicVoxelRenderer = nullptr;
    adaptiveTerrain::AdaptiveTerrainRenderer* adaptiveTerrainRenderer = nullptr;
    prismaticMeshlets::PrismaticColumnMeshletRenderer* prismaticColumnMeshletRenderer = nullptr;
    gpuFluid::GpuFluidRenderer* gpuFluidRenderer = nullptr;
    unifiedFluid::UnifiedFluidPipelineRenderer* unifiedFluidRenderer = nullptr;
    gpuSurfels::GpuSurfelRenderer* gpuSurfelRenderer = nullptr;
    sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer = nullptr;
    terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoTilePoolBindings{};
    const proceduralPbrCache::ProceduralPbrTextureCache* proceduralPbrTextureCache = nullptr;
    const VolumetricPlumeRenderer* volumetricPlumeRenderer = nullptr;
    visibilityBuffer::VisibilityBufferRenderer* visibilityBufferRenderer = nullptr;
    virtualShadowMaps::VirtualShadowMapRenderer* virtualShadowMapRenderer = nullptr;
    virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer = nullptr;
    contactShadows::ContactShadowsRenderer* contactShadowsRenderer = nullptr;
    visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionRenderer* visibilityBitmaskOcclusionRenderer = nullptr;
    radianceCascades::RadianceCascadesRenderer* radianceCascadesRenderer = nullptr;
    epipolarGodRays::EpipolarGodRaysRenderer* epipolarGodRaysRenderer = nullptr;
    volumetricFog::VolumetricFogRenderer* volumetricFogRenderer = nullptr;
    temporalSuperResolution::TemporalSuperResolutionPass* temporalSuperResolutionPass = nullptr;
    filmicPostProcess::FilmicPostProcess* filmicPostProcess = nullptr;
    renderGraph::TransientGpuResourcePool* transientResourcePool = nullptr;
    const PlanetSurfacePreparedFrame* preparedFrame = nullptr;
    const PlanetSurfaceFrameTargetPlan* frameTargetPlan = nullptr;
    const engine::surfaceExplorer::SurfaceExplorer* explorer = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const PlanetSurfaceDrawOptions* drawOptions = nullptr;
    bool snapPostProcessExposure = false;
};

} // namespace world
} // namespace derivean::render
