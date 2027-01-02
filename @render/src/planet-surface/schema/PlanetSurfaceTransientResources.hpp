#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

// Canonical logical transient 2D texture identifiers for a single planetary surface frame.
enum class PlanetSurfaceTransientTextureIdentifier : std::uint32_t {
    VisibilityHardwareDepth = 0U,
    MainSceneDepthTarget = 1U,
    VisibilityBitmaskRaw = 2U,
    VisibilityBitmaskFiltered = 3U,
    RadianceCascadesSceneProxy = 4U,
    SkyAtmosphereInscatter = 5U,
    FluidOpaqueColorCopy = 6U,
    FilmicHdrSceneTarget = 7U,
    FilmicBloomMipZero = 8U,
    CoarseVrsRadiance = 9U,
};

// Canonical logical transient linear GPU buffer identifiers for a single planetary surface frame.
enum class PlanetSurfaceTransientBufferIdentifier : std::uint32_t {
    HierarchicalDepthScratchA = 0U,
    HierarchicalDepthScratchB = 1U,
    VirtualShadowDirtyPageWorkList = 2U,
    VirtualShadowPatchPageDrawPairs = 3U,
    VirtualTerrainDirtyPageWorkList = 4U,
    DeferredTileIndirectDraw = 5U,
    DeferredClassifiedTileRecords = 6U,
    EpipolarSliceEndpoints = 7U,
    EpipolarRaymarchWorkList = 8U,
    ResolvedSurfaceBuffer = 9U,
    SoftwareVisibilityBuffer = 10U,
};

// Persistent non-transient GPU resources tracked by the FrameGraph async-compute DAG scheduler for exact
// RAW/WAR/WAW hazard analysis without inflating logical transient VRAM accounting.
enum class PlanetSurfaceExternalResourceIdentifier : std::uint32_t {
    ColumnContextClipmap = 0U,
    DirectTransmittanceLookup = 1U,
    AerialFroxelLookup = 2U,
    HorizonPanoramaCache = 3U,
    AdaptiveTerrainGeometry = 4U,
    AdaptiveTerrainRasterQueues = 5U,
    GpuFluidOpaqueCull = 6U,
    GpuFluidTranslucentCull = 7U,
    VisibilityPayloadTexture = 8U,
    VisibilityDepthBuffer = 9U,
    HierarchicalDepthPyramid = 10U,
    VirtualShadowPagePool = 11U,
    VirtualTerrainTextureAtlases = 12U,
    ContactShadowOutputTexture = 13U,
    RadianceCascadesIrradiance = 14U,
    EpipolarScatteringTextures = 15U,
    ActiveSceneColorTarget = 16U,
    VolumetricFogHistory = 17U,
    VolumetricFogIntegrated = 18U,
};

// Resolved physical SDL_GPU handles for all transient resources participating in a single planetary surface frame.
struct PlanetSurfaceTransientHandles {
    SDL_GPUTexture* visibilityHardwareDepthTexture = nullptr;
    SDL_GPUTexture* visibilityBitmaskRawTexture = nullptr;
    SDL_GPUTexture* visibilityBitmaskFilteredTexture = nullptr;
    SDL_GPUTexture* radianceCascadesSceneProxyTexture = nullptr;
    SDL_GPUTexture* skyAtmosphereInscatterTexture = nullptr;
    SDL_GPUTexture* fluidOpaqueColorCopyTexture = nullptr;
    SDL_GPUTexture* filmicBloomMipZeroTexture = nullptr;
    SDL_GPUTexture* coarseVrsRadianceTexture = nullptr;

    SDL_GPUBuffer* softwareVisibilityBuffer = nullptr;
    SDL_GPUBuffer* hierarchicalDepthScratchBufferA = nullptr;
    SDL_GPUBuffer* hierarchicalDepthScratchBufferB = nullptr;
    SDL_GPUBuffer* virtualShadowDirtyPageWorkListBuffer = nullptr;
    SDL_GPUBuffer* virtualShadowPatchPageDrawPairsBuffer = nullptr;
    SDL_GPUBuffer* virtualTerrainDirtyPageWorkListBuffer = nullptr;
    SDL_GPUBuffer* deferredTileIndirectDrawBuffer = nullptr;
    SDL_GPUBuffer* deferredClassifiedTileRecordsBuffer = nullptr;
    SDL_GPUBuffer* epipolarSliceEndpointsBuffer = nullptr;
    SDL_GPUBuffer* epipolarRaymarchWorkListBuffer = nullptr;
};

} // namespace derivean::render::world
