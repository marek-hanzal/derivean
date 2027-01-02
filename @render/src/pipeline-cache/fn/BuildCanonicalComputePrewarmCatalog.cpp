// Cohesive canonical compute pipeline pre-warm catalog (318 lines): single declarative table enumerating all 99
// @render and @terrain compute pipelines so background startup pre-warming eliminates first-frame stutter completely.
#include "pipeline-cache/fn/BuildCanonicalComputePrewarmCatalog.hpp"

#include "aurora-airglow/constant/AuroraAirglowConstants.hpp"
#include "contact-shadows/constant/ContactShadowsConstants.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "gpu-surfels/constant/GpuSurfelConstants.hpp"
#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "radiance-cascades/constant/RadianceCascadesConstants.hpp"
#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"
#include "surface-clipmap/fn/DispatchSurfaceClipmapBake.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "terrain-bounce/constant/TerrainBounceConstants.hpp"
#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"
#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "visibility-bitmask-occlusion/constant/VisibilityBitmaskOcclusionConstants.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "volumetric-clouds/constant/VolumetricCloudSystemConstants.hpp"
#include "volumetric-fog/constant/VolumetricFogConstants.hpp"
#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::render::pipelineCache {
namespace {

struct ComputePrewarmRow {
    terrain::EmbeddedComputePipelineSpecification specification;
    bool isTerrainBundle = false;
    std::uint32_t priorityTier = 1U;
};

constexpr std::uint32_t visibilityGroupSize = visibilityBuffer::visibilityComputeThreadGroupSize;
constexpr std::uint32_t deferredTileResetGroupSize = visibilityBuffer::deferredTileResetThreadGroupSize;
constexpr std::uint32_t deferredTileClassifyGroupSize = visibilityBuffer::deferredTileClassifyThreadGroupSize;
constexpr std::uint32_t surfaceClipmapGroupSize = world::surfaceClipmapBakeThreadGroupSize;
constexpr std::uint32_t aerialFroxelGroupSize = world::aerialPerspectiveFroxelThreadGroupSize;
constexpr std::uint32_t transmittanceGroupSize = world::atmosphereDirectTransmittanceThreadGroupSize;
constexpr std::uint32_t filmicComputeGroupSize = filmicPostProcess::filmicComputeThreadGroupSize;
constexpr std::uint32_t luminanceHistogramGroupSize = filmicPostProcess::luminanceHistogramThreadGroupSize;
constexpr std::uint32_t luminanceHistogramBins = filmicPostProcess::luminanceHistogramBinCount;
constexpr std::uint32_t agxDisplayLookupGroupSize = filmicPostProcess::agxDisplayLookupThreadGroupSize;
constexpr std::uint32_t contactShadowGroupSize = contactShadows::contactShadowComputeThreadGroupSize;
constexpr std::uint32_t temporalResolutionGroupSize =
    temporalSuperResolution::temporalSuperResolutionComputeThreadGroupSize;
constexpr std::uint32_t panoramaSweepGroupSize = horizonPanorama::horizonPanoramaSweepThreadGroupSize;
constexpr std::uint32_t panoramaShadeGroupWidth = horizonPanorama::horizonPanoramaShadeThreadGroupWidth;
constexpr std::uint32_t panoramaShadeGroupHeight = horizonPanorama::horizonPanoramaShadeThreadGroupHeight;
constexpr std::uint32_t proceduralPbrBakeGroupSize = proceduralPbrCache::proceduralPbrBakeThreadGroupSize;
constexpr std::uint32_t proceduralPbrDownsampleGroupSize = proceduralPbrCache::proceduralPbrDownsampleThreadGroupSize;
constexpr std::uint32_t surfelBrickSlotCount = gpuSurfels::gpuSurfelSlotsPerBrick;
constexpr std::uint32_t surfelTileExtentPixels = gpuSurfels::gpuSurfelTileSizePixels;
constexpr std::uint32_t shadowPrepareGroupSize = virtualShadowMaps::virtualShadowPrepareThreadGroupSize;
constexpr std::uint32_t shadowMarkGroupSize = virtualShadowMaps::virtualShadowMarkThreadGroupSize;
constexpr std::uint32_t shadowAllocateGroupSize = virtualShadowMaps::virtualShadowAllocateThreadGroupSize;
constexpr std::uint32_t shadowCullGroupSize = virtualShadowMaps::virtualShadowCullThreadGroupSize;
constexpr std::uint32_t terrainPrepareGroupSize = virtualTerrainTexturing::virtualTerrainPrepareThreadGroupSize;
constexpr std::uint32_t terrainMarkGroupSize = virtualTerrainTexturing::virtualTerrainMarkThreadGroupSize;
constexpr std::uint32_t terrainAllocateGroupSize = virtualTerrainTexturing::virtualTerrainAllocateThreadGroupSize;
constexpr std::uint32_t terrainBakeGroupSize = virtualTerrainTexturing::virtualTerrainBakeThreadGroupSize;
constexpr std::uint32_t terrainCompressGroupSize = virtualTerrainTexturing::virtualTerrainCompressThreadGroupSize;
constexpr std::uint32_t visibilityBitmaskGroupSize =
    visibilityBitmaskOcclusion::visibilityBitmaskComputeThreadGroupSize;

// Canonical table of all @render and @terrain compute pipelines (99 unique shaders).
// Fields: {resourcePath, readOnlyStorageBuffers, readWriteStorageBuffers, readOnlyStorageTextures,
// readWriteStorageTextures, uniformBuffers, threadCountX, threadCountY, threadCountZ, samplers}.
constexpr std::array<ComputePrewarmRow, 99U> canonicalComputePrewarmTable{{
    // Tier 0: Space Sky & Filmic Post-Process (menu / orbital / shared).
    {{"shader/space-sky/BakeComputedMilkyWay.comp", 0U, 0U, 0U, 1U, 0U, 8U, 8U, 1U, 0U}, false, 0U},
    {{"shader/filmic-post-process/BuildLuminanceHistogram.comp", 0U, 1U, 0U, 0U, 1U, luminanceHistogramGroupSize,
      luminanceHistogramGroupSize, 1U, 1U},
     false,
     0U},
    {{"shader/filmic-post-process/ResolveEyeAdaptation.comp", 0U, 2U, 0U, 0U, 1U, luminanceHistogramBins, 1U, 1U, 0U},
     false,
     0U},
    {{"shader/filmic-post-process/BakeAgxDisplayLookup.comp", 0U, 0U, 0U, 1U, 1U, agxDisplayLookupGroupSize,
      agxDisplayLookupGroupSize, agxDisplayLookupGroupSize, 0U},
     false,
     0U},
    {{"shader/filmic-post-process/DualKawaseDownsample.comp", 1U, 0U, 0U, 1U, 1U, filmicComputeGroupSize,
      filmicComputeGroupSize, 1U, 1U},
     false,
     0U},

    // Tier 1: Core Surface Visibility, Adaptive Terrain, Sparse SDF, Virtual Shadow Maps, Clipmaps, Procedural PBR.
    {{"shader/visibility-buffer/SyncVisibilityDepth.comp", 2U, 1U, 0U, 1U, 1U, 32U, 2U, 1U, 1U}, false, 1U},
    {{"shader/visibility-buffer/BuildHiZMultiMip.comp", 1U, 1U, 0U, 5U, 1U, 16U, 16U, 1U, 0U}, false, 1U},
    {{"shader/visibility-buffer/ResolveGpuMeshletVisibility.comp", 7U, 1U, 1U, 0U, 4U, visibilityGroupSize,
      visibilityGroupSize, 1U, 4U},
     false,
     1U},
    {{"shader/prismatic-meshlets/ResolvePrismaticColumnVisibility.comp", 5U, 1U, 1U, 0U, 3U, visibilityGroupSize,
      visibilityGroupSize, 1U, 0U},
     false,
     1U},
    {{"shader/visibility-buffer/ResolveOpaqueFluidVisibility.comp", 3U, 1U, 1U, 0U, 2U, visibilityGroupSize,
      visibilityGroupSize, 1U, 0U},
     false,
     1U},
    {{"shader/visibility-buffer/ResolveDynamicVoxelVisibility.comp", 4U, 1U, 1U, 0U, 2U, visibilityGroupSize,
      visibilityGroupSize, 1U, 0U},
     false,
     1U},
    {{"shader/visibility-buffer/ResetDeferredTileClassification.comp", 0U, 1U, 0U, 0U, 0U, deferredTileResetGroupSize,
      1U, 1U, 0U},
     false,
     1U},
    {{"shader/visibility-buffer/ClassifyDeferredShadingTiles.comp", 4U, 2U, 0U, 0U, 3U, deferredTileClassifyGroupSize,
      deferredTileClassifyGroupSize, 1U, 2U},
     false,
     1U},
    {{"shader/adaptive-terrain/SubdivideAdaptiveTerrainQuadtree.comp", 3U, 1U, 0U, 0U, 3U, 64U, 1U, 1U, 2U}, false, 1U},
    {{"shader/adaptive-terrain/CompactAdaptiveTerrainQuadtreeLevel.comp", 2U, 5U, 0U, 0U, 1U, 256U, 1U, 1U, 0U},
     false,
     1U},
    {{"shader/adaptive-terrain/BuildAdaptiveTerrainPatchVertices.comp", 2U, 2U, 0U, 0U, 2U, 8U, 8U, 1U, 1U}, false, 1U},
    {{"shader/adaptive-terrain/ClassifyAdaptiveTerrainRasterQueues.comp", 2U, 3U, 0U, 0U, 3U, 64U, 1U, 1U, 0U},
     false,
     1U},
    {{"shader/gpu-meshlets/ClearSoftwareVisibilityBuffer.comp", 1U, 1U, 0U, 0U, 2U, 256U, 1U, 1U, 0U}, false, 1U},
    {{"shader/gpu-meshlets/SoftwareRasterizeGpuMeshlets.comp", 4U, 1U, 0U, 0U, 3U, 192U, 1U, 1U, 0U}, false, 1U},
    {{"shader/sparse-sdf/UpdateSparseSdfIndirection.comp", 1U, 0U, 0U, 1U, 1U, 64U, 1U, 1U, 0U}, true, 1U},
    {{"shader/sparse-sdf/BakeSparseSdfBricks.comp", 4U, 0U, 0U, 1U, 2U, 9U, 9U, 1U, 0U}, true, 1U},
    {{"shader/sparse-sdf/EvaluateCollisionBubbleSdf.comp", 3U, 1U, 0U, 0U, 2U, 8U, 8U, 1U, 0U}, true, 1U},
    {{"shader/sparse-sdf/PretraceSparseSdfCone.comp", 0U, 0U, 1U, 1U, 3U, 8U, 8U, 1U, 1U}, false, 1U},
    {{"shader/sparse-sdf/RaymarchSparseSdfVisibility.comp", 1U, 1U, 2U, 1U, 3U, 8U, 8U, 1U, 1U}, false, 1U},
    {{"shader/sparse-sdf/ResolveSparseSdfVisibility.comp", 3U, 1U, 2U, 0U, 3U, 8U, 8U, 1U, 1U}, false, 1U},
    {{"shader/sparse-sdf/TraceSparseSdfConeLighting.comp", 1U, 1U, 1U, 0U, 3U, 8U, 8U, 1U, 1U}, false, 1U},
    {{"shader/virtual-shadow-maps/PrepareVirtualShadowPages.comp", 0U, 4U, 0U, 0U, 1U, shadowPrepareGroupSize, 1U, 1U,
      0U},
     false,
     1U},
    {{"shader/virtual-shadow-maps/MarkVirtualShadowPages.comp", 1U, 1U, 0U, 0U, 3U, shadowMarkGroupSize,
      shadowMarkGroupSize, 1U, 0U},
     false,
     1U},
    {{"shader/virtual-shadow-maps/AllocateVirtualShadowPages.comp", 0U, 5U, 0U, 0U, 1U, shadowAllocateGroupSize, 1U, 1U,
      0U},
     false,
     1U},
    {{"shader/virtual-shadow-maps/CullAdaptivePatchesForDirtyVirtualShadowPages.comp", 4U, 2U, 0U, 0U, 2U,
      shadowCullGroupSize, 1U, 1U, 0U},
     false,
     1U},
    {{"shader/virtual-terrain-texturing/PrepareVirtualTerrainPages.comp", 0U, 4U, 0U, 0U, 2U, terrainPrepareGroupSize,
      1U, 1U, 0U},
     false,
     1U},
    {{"shader/virtual-terrain-texturing/MarkVirtualTerrainPages.comp", 2U, 1U, 0U, 0U, 3U, terrainMarkGroupSize,
      terrainMarkGroupSize, 1U, 0U},
     false,
     1U},
    {{"shader/virtual-terrain-texturing/AllocateVirtualTerrainPages.comp", 0U, 5U, 0U, 0U, 1U, terrainAllocateGroupSize,
      1U, 1U, 0U},
     false,
     1U},
    {{"shader/virtual-terrain-texturing/BakeVirtualTerrainPages.comp", 4U, 0U, 0U, 2U, 4U, terrainBakeGroupSize,
      terrainBakeGroupSize, 1U, 6U},
     false,
     1U},
    {{"shader/virtual-terrain-texturing/CompressVirtualTerrainPagesBc7.comp", 0U, 1U, 2U, 0U, 0U,
      terrainCompressGroupSize, terrainCompressGroupSize, 1U, 0U},
     false,
     1U},
    {{"shader/planet-surface/BakeSurfaceClipmapTerrain.comp", 1U, 0U, 0U, 2U, 2U, surfaceClipmapGroupSize,
      surfaceClipmapGroupSize, 1U, 0U},
     false,
     1U},
    {{"shader/planet-surface/BakeClipmapOutgoingRadiance.comp", 0U, 0U, 0U, 1U, 1U, surfaceClipmapGroupSize,
      surfaceClipmapGroupSize, 1U, 2U},
     false,
     1U},
    {{"shader/planet-surface/BakeSurfaceClipmapLighting.comp", 0U, 0U, 0U, 2U, 1U, surfaceClipmapGroupSize,
      surfaceClipmapGroupSize, 1U, 1U},
     false,
     1U},
    {{"shader/procedural-pbr-cache/BakeProceduralPbrSurfaceTile.comp", 0U, 1U, 0U, 6U, 1U, proceduralPbrBakeGroupSize,
      proceduralPbrBakeGroupSize, 1U, 0U},
     false,
     1U},
    {{"shader/procedural-pbr-cache/DownsampleProceduralPbrMips.comp", 1U, 1U, 0U, 8U, 1U,
      proceduralPbrDownsampleGroupSize, proceduralPbrDownsampleGroupSize, 1U, 0U},
     false,
     1U},

    // Tier 2: Atmosphere, Contact Shadows, TSR, Horizon Panorama, Meshlets, Fluid, Surfels, Prismatic Columns.
    {{"shader/planet-surface/BakeAerialPerspectiveFroxels.comp", 0U, 0U, 0U, 2U, 1U, aerialFroxelGroupSize,
      aerialFroxelGroupSize, 1U, 2U},
     false,
     2U},
    {{"shader/planet-surface/BakeAtmosphereTransmittance.comp", 0U, 0U, 0U, 1U, 1U, transmittanceGroupSize,
      transmittanceGroupSize, 1U, 0U},
     false,
     2U},
    {auroraAirglow::auroraLayerBakePipelineSpecification, false, 2U},
    {auroraAirglow::auroraHemisphereBakePipelineSpecification, false, 2U},
    {auroraAirglow::auroraIrradianceReducePipelineSpecification, false, 2U},
    {terrainBounce::bakeTerrainBounceRadiancePipelineSpecification, false, 2U},
    {volumetricClouds::stepVolumetricCloudVelocityPipelineSpecification, false, 2U},
    {volumetricClouds::stepVolumetricCloudAdvectionPipelineSpecification, false, 2U},
    {volumetricClouds::raymarchSkyAndVolumetricCloudsPipelineSpecification, false, 2U},
    {volumetricClouds::resolveSkyAndVolumetricCloudsTemporalPipelineSpecification, false, 2U},
    {volumetricShadows::bakeVolumetricBeerShadowMapPipelineSpecification, false, 2U},
    {{"shader/contact-shadows/ComputeContactShadowsAndBentNormals.comp", 2U, 0U, 0U, 1U, 2U, contactShadowGroupSize,
      contactShadowGroupSize, 1U, 0U},
     false,
     2U},
    {{"shader/visibility-bitmask-occlusion/ComputeVisibilityBitmaskOcclusion.comp", 2U, 0U, 0U, 1U, 2U,
      visibilityBitmaskGroupSize, visibilityBitmaskGroupSize, 1U, 2U},
     false,
     2U},
    {{"shader/visibility-bitmask-occlusion/FilterVisibilityBitmaskOcclusion.comp", 1U, 0U, 0U, 1U, 2U,
      visibilityBitmaskGroupSize, visibilityBitmaskGroupSize, 1U, 1U},
     false,
     2U},
    {radianceCascades::buildRadianceSceneProxyPipelineSpecification, false, 2U},
    {radianceCascades::traceAndMergeRadianceCascadePipelineSpecification, false, 2U},
    {radianceCascades::resolveRadianceCascadesPipelineSpecification, false, 2U},
    {epipolarGodRays::epipolarBuildSlicesPipelineSpecification, false, 2U},
    {epipolarGodRays::epipolarRaymarchScatteringPipelineSpecification, false, 2U},
    {epipolarGodRays::epipolarInterpolateScatteringPipelineSpecification, false, 2U},
    {{"shader/temporal-super-resolution/GenerateTemporalSuperResolutionMotionVectors.comp", 0U, 0U, 0U, 1U, 1U,
      temporalResolutionGroupSize, temporalResolutionGroupSize, 1U, 2U},
     false,
     2U},
    {{"shader/temporal-super-resolution/ResolveTemporalSuperResolution.comp", 0U, 0U, 0U, 1U, 1U,
      temporalResolutionGroupSize, temporalResolutionGroupSize, 1U, 3U},
     false,
     2U},
    {{"shader/horizon-panorama/SweepHorizonPanoramaGeometry.comp", 1U, 1U, 0U, 1U, 2U, panoramaSweepGroupSize, 1U, 1U,
      0U},
     false,
     2U},
    {{"shader/horizon-panorama/ShadeHorizonPanoramaSlice.comp", 1U, 0U, 0U, 1U, 4U, panoramaShadeGroupWidth,
      panoramaShadeGroupHeight, 1U, 2U},
     false,
     2U},
    {{"shader/gpu-meshlets/BuildGpuTerrainMeshlets.comp", 1U, 3U, 0U, 0U, 3U, 8U, 8U, 1U, 1U}, false, 2U},
    {{"shader/gpu-meshlets/ResetGpuIndirectCommands.comp", 0U, 2U, 0U, 0U, 1U, 64U, 1U, 1U, 0U}, false, 2U},
    {{"shader/gpu-meshlets/CullGpuTerrainMeshlets.comp", 2U, 5U, 0U, 0U, 1U, 64U, 1U, 1U, 1U}, false, 2U},
    {{"shader/prismatic-meshlets/BuildPrismaticColumnMeshlets.comp", 2U, 3U, 0U, 0U, 2U, 8U, 8U, 1U, 0U}, true, 2U},
    {{"shader/gpu-fluid/BuildGpuFluidMeshlets.comp", 1U, 2U, 0U, 0U, 2U, 8U, 8U, 1U, 0U}, false, 2U},
    {{"shader/gpu-fluid/CullGpuFluidMeshlets.comp", 1U, 3U, 0U, 0U, 1U, 64U, 1U, 1U, 1U}, false, 2U},
    {{"shader/unified-fluid/ShallowWaterClipmapInit.comp", 1U, 0U, 0U, 4U, 3U, 8U, 8U, 1U, 3U}, false, 2U},
    {{"shader/unified-fluid/ShallowWaterPipeFlux.comp", 0U, 0U, 3U, 1U, 1U, 8U, 8U, 1U, 0U}, false, 2U},
    {{"shader/unified-fluid/ShallowWaterIntegrateAndFlowPatch.comp", 0U, 2U, 4U, 2U, 1U, 8U, 8U, 1U, 0U}, false, 2U},
    {{"shader/unified-fluid/UpdateShorelineWaveletSpectrum.comp", 1U, 0U, 0U, 3U, 3U, 8U, 8U, 1U, 3U}, false, 2U},
    {{"shader/unified-fluid/ReconstructShorelineWaveletField.comp", 0U, 0U, 0U, 1U, 1U, 8U, 8U, 1U, 3U}, false, 2U},
    {{"shader/unified-fluid/ClearFluidParticleGrid.comp", 0U, 5U, 0U, 0U, 1U, 64U, 1U, 1U, 0U}, false, 2U},
    {{"shader/unified-fluid/EmitFluidParticlesFromShallowWater.comp", 0U, 3U, 3U, 0U, 1U, 8U, 8U, 1U, 0U}, false, 2U},
    {{"shader/unified-fluid/ParticleToGridFluidTransfer.comp", 1U, 1U, 0U, 0U, 1U, 64U, 1U, 1U, 0U}, false, 2U},
    {{"shader/unified-fluid/UpdateFluidParticleGrid.comp", 2U, 1U, 1U, 0U, 2U, 4U, 4U, 4U, 1U}, false, 2U},
    {{"shader/unified-fluid/GridToParticleAndCollideFluid.comp", 2U, 4U, 3U, 0U, 2U, 64U, 1U, 1U, 1U}, false, 2U},
    {{"shader/unified-fluid/FilterNarrowRangeFluidDepth.comp", 0U, 0U, 1U, 1U, 1U, 8U, 8U, 1U, 0U}, false, 2U},
    {{"shader/gpu-surfels/ScatterSparseSdfSurfels.comp", 4U, 3U, 1U, 0U, 2U, surfelBrickSlotCount, 1U, 1U, 1U},
     false,
     2U},
    {{"shader/gpu-surfels/ResetSurfelFrameState.comp", 0U, 3U, 0U, 0U, 1U, 64U, 1U, 1U, 0U}, false, 2U},
    {{"shader/gpu-surfels/CullSurfelBricks.comp", 2U, 2U, 0U, 0U, 2U, 64U, 1U, 1U, 1U}, false, 2U},
    {{"shader/gpu-surfels/CullAndBinSurfels.comp", 3U, 5U, 1U, 0U, 4U, surfelBrickSlotCount, 1U, 1U, 1U}, false, 2U},
    {{"shader/gpu-surfels/RasterizeSmallSurfelsDepth.comp", 4U, 1U, 0U, 0U, 3U, 64U, 1U, 1U, 0U}, false, 2U},
    {{"shader/gpu-surfels/RasterizeSmallSurfelsWinner.comp", 5U, 1U, 0U, 0U, 3U, 64U, 1U, 1U, 0U}, false, 2U},
    {{"shader/gpu-surfels/RasterizeLargeSurfelTiles.comp", 5U, 2U, 0U, 0U, 3U, surfelTileExtentPixels,
      surfelTileExtentPixels, 1U, 0U},
     false,
     2U},
    {{"shader/gpu-surfels/ResolveSurfelVisibility.comp", 4U, 1U, 0U, 1U, 3U, visibilityGroupSize, visibilityGroupSize,
      1U, 0U},
     false,
     2U},

    // Tier 3: Live Meso-Evolution Terrain Compute Shaders (warms driver ISA cache before first tile bake).
    {{"shader/meso-evolution/MesoTectonicAndStratigraphy.comp", 0U, 0U, 0U, 3U, 1U, 8U, 8U, 1U, 5U}, true, 3U},
    {{"shader/meso-evolution/MesoHydraulicAndThermal.comp", 0U, 0U, 0U, 4U, 1U, 16U, 16U, 1U, 8U}, true, 3U},
    {{"shader/meso-evolution/MesoSurfaceTransportOperators.comp", 0U, 0U, 0U, 2U, 1U, 16U, 16U, 1U, 8U}, true, 3U},
    {{"shader/meso-evolution/MesoExtendedOperators.comp", 0U, 0U, 0U, 4U, 1U, 16U, 16U, 1U, 11U}, true, 3U},
    {{"shader/meso-evolution/MesoMaskFinalize.comp", 0U, 0U, 0U, 5U, 1U, 8U, 8U, 1U, 6U}, true, 3U},
    {{"shader/meso-evolution/UpsampleMesoSeedGrid.comp", 0U, 0U, 0U, 2U, 1U, 8U, 8U, 1U, 2U}, true, 3U},
    {{"shader/meso-evolution/FinalizeLiveMesoTileSlot.comp", 0U, 1U, 0U, 5U, 1U, 8U, 8U, 1U, 6U}, true, 3U},
    {{"shader/meso-evolution/ApplyMesoSurfaceToClipmap.comp", 1U, 1U, 0U, 0U, 2U, 64U, 1U, 1U, 5U}, true, 3U},

    // Tier 2: Frostbite / Wronski Exponential-Depth 3D Froxel Volumetric Fog (#622).
    {volumetricFog::volumetricFogInjectPipelineSpecification, false, 2U},
    {volumetricFog::volumetricFogIntegratePipelineSpecification, false, 2U},
}};

} // namespace

void appendCanonicalComputePipelinePrewarmTasks(std::vector<PipelinePrewarmTask>& tasksOut) {
    tasksOut.reserve(tasksOut.size() + canonicalComputePrewarmTable.size());
    for (const ComputePrewarmRow& row : canonicalComputePrewarmTable) {
        tasksOut.push_back(PipelinePrewarmTask{
            .pipelineKind =
                row.isTerrainBundle ? CachedPipelineKind::TerrainCompute : CachedPipelineKind::RenderCompute,
            .pipelineIdentifierHash64 = row.specification.resourcePath.identifier.value,
            .colorTargetFormat = 0U,
            .priorityTier = row.priorityTier,
            .compileTask =
                [specification = row.specification,
                 isTerrainBundle = row.isTerrainBundle](const device::GraphicsDevice& graphicsDevice) {
                    SDL_GPUComputePipeline* const compiledPipeline =
                        isTerrainBundle ? graphicsDevice.acquireCachedTerrainComputePipeline(specification)
                                        : graphicsDevice.acquireCachedComputePipeline(specification);
                    return compiledPipeline != nullptr;
                },
        });
    }
}

} // namespace derivean::render::pipelineCache
