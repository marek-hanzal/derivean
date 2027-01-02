// Cohesive planetary surface render-graph topology declaration and handle binder (745 lines): maps every intra-frame
// transient texture, transient work buffer, persistent external resource hazard edge, and Graphics vs AsyncCompute pass
// node across Atmosphere Froxels, Horizon Panorama, Visibility, SW Raster, Hi-Z, VSM, SVT, Contact Shadows, VBAO,
// Radiance Cascades, Deferred Tile Classification, Sky, Translucent Fluid, Epipolar God Rays, TSR, and Filmic Bloom
// into one declarative Frostbite FrameGraph definition (O'Donnell GDC 2017; docs/credits.md).
#include "planet-surface/fn/BuildPlanetSurfaceRenderGraph.hpp"

#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "radiance-cascades/constant/RadianceCascadesConstants.hpp"
#include "radiance-cascades/fn/RadianceCascadesLayoutHelpers.hpp"
#include "render-graph/schema/ExternalTransientResourceBindings.hpp"
#include "render-graph/schema/RenderGraphQueueClass.hpp"
#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapUniforms.hpp"
#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingUniforms.hpp"
#include "visibility-bitmask-occlusion/constant/VisibilityBitmaskOcclusionConstants.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <algorithm>
#include <utility>

namespace derivean::render::world {
namespace {

[[nodiscard]] constexpr std::uint32_t reduceExtentFourMipLevels(std::uint32_t extent) noexcept {
    for (int step = 0; step < 4; ++step) {
        extent = extent > 1U ? (extent / 2U) : 1U;
    }
    return extent;
}

} // namespace

std::uint64_t computePlanetSurfaceRenderGraphTopologyHash(
    const PlanetSurfaceRenderGraphTopologyInputs& inputs) noexcept {
    std::uint64_t hash = 14695981039346656037ULL;
    const auto mixValue = [&](std::uint64_t value) noexcept {
        hash ^= value;
        hash *= 1099511628211ULL;
    };
    mixValue(inputs.backingWidthPixels);
    mixValue(inputs.backingHeightPixels);
    mixValue(inputs.skyLayerWidthPixels);
    mixValue(inputs.skyLayerHeightPixels);
    mixValue(inputs.hasAtmosphere ? 1ULL : 0ULL);
    mixValue(inputs.useLinearHdrPipeline ? 1ULL : 0ULL);
    mixValue(inputs.useTemporalSuperResolution ? 1ULL : 0ULL);
    mixValue(inputs.hdrSceneSupportsComputeStorageWrite ? 1ULL : 0ULL);
    mixValue(inputs.hasResolvedSurfaceBuffer ? 1ULL : 0ULL);
    mixValue(inputs.enableAliasing ? 1ULL : 0ULL);
    mixValue(inputs.enableAsyncComputeOverlap ? 1ULL : 0ULL);
    mixValue(inputs.enableAuxiliaryAsyncCommandBuffer ? 1ULL : 0ULL);
    return hash;
}

renderGraph::RenderGraphDefinition buildPlanetSurfaceRenderGraphDefinition(
    const PlanetSurfaceRenderGraphTopologyInputs& inputs) {
    renderGraph::RenderGraphDefinition graph{};
    graph.enableAliasing = inputs.enableAliasing;
    graph.enableAsyncComputeOverlap = inputs.enableAsyncComputeOverlap;
    graph.enableAuxiliaryAsyncCommandBuffer = inputs.enableAuxiliaryAsyncCommandBuffer;
    if (inputs.backingWidthPixels == 0U || inputs.backingHeightPixels == 0U) {
        return graph;
    }

    const std::uint32_t backingWidthPixels = inputs.backingWidthPixels;
    const std::uint32_t backingHeightPixels = inputs.backingHeightPixels;
    const std::uint32_t halfWidthPixels = std::max(1U, (backingWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (backingHeightPixels + 1U) / 2U);
    const std::uint32_t bloomMipZeroWidthPixels = std::max(1U, backingWidthPixels / 2U);
    const std::uint32_t bloomMipZeroHeightPixels = std::max(1U, backingHeightPixels / 2U);
    const bool skyInscatterActive =
        inputs.hasAtmosphere && inputs.skyLayerWidthPixels > 0U && inputs.skyLayerHeightPixels > 0U;
    const bool filmicHdrTransientActive =
        inputs.useLinearHdrPipeline && inputs.useTemporalSuperResolution && inputs.hdrSceneSupportsComputeStorageWrite;

    const radianceCascades::RadianceCascadesBackingLayout radianceLayout =
        radianceCascades::computeRadianceCascadesBackingLayout(backingWidthPixels, backingHeightPixels);

    const std::uint32_t mipFourWidth = reduceExtentFourMipLevels(backingWidthPixels);
    const std::uint32_t mipFourHeight = reduceExtentFourMipLevels(backingHeightPixels);
    const std::uint32_t mipEightWidth = reduceExtentFourMipLevels(mipFourWidth);
    const std::uint32_t mipEightHeight = reduceExtentFourMipLevels(mipFourHeight);
    const std::uint32_t hierarchicalDepthScratchABytes = std::max(16U, mipFourWidth * mipFourHeight * 4U);
    const std::uint32_t hierarchicalDepthScratchBBytes = std::max(16U, mipEightWidth * mipEightHeight * 4U);

    const std::uint32_t tileGridWidth = (backingWidthPixels + visibilityBuffer::deferredShadingTileSizePixels - 1U) /
                                        visibilityBuffer::deferredShadingTileSizePixels;
    const std::uint32_t tileGridHeight = (backingHeightPixels + visibilityBuffer::deferredShadingTileSizePixels - 1U) /
                                         visibilityBuffer::deferredShadingTileSizePixels;
    const std::uint32_t tileCapacityPerBin = std::max(tileGridWidth * tileGridHeight, 1U);

    constexpr SDL_GPUTextureUsageFlags depthSamplerUsage =
        SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    constexpr SDL_GPUTextureUsageFlags computeSampledUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags colorSampledUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    constexpr SDL_GPUTextureUsageFlags bloomMipUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;

    const auto textureId = [](PlanetSurfaceTransientTextureIdentifier identifier) constexpr noexcept {
        return toTransientResourceIdentifier(identifier);
    };
    const auto bufferId = [](PlanetSurfaceTransientBufferIdentifier identifier) constexpr noexcept {
        return toTransientResourceIdentifier(identifier);
    };
    const auto externalResourceIdentifier = [](PlanetSurfaceExternalResourceIdentifier identifier) constexpr noexcept {
        return toExternalResourceIdentifier(identifier);
    };

    graph.textures = {
        {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityHardwareDepth), "VisibilityHardwareDepth",
         visibilityBuffer::visibilityHardwareDepthFormat, depthSamplerUsage, backingWidthPixels, backingHeightPixels,
         1U, SDL_GPU_SAMPLECOUNT_1, false, false},
        {textureId(PlanetSurfaceTransientTextureIdentifier::MainSceneDepthTarget), "MainSceneDepthTarget",
         visibilityBuffer::visibilityHardwareDepthFormat, depthSamplerUsage, backingWidthPixels, backingHeightPixels,
         1U, SDL_GPU_SAMPLECOUNT_1, true, false},
        {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskRaw), "VisibilityBitmaskRaw",
         visibilityBitmaskOcclusion::visibilityBitmaskTextureFormat, computeSampledUsage, halfWidthPixels,
         halfHeightPixels, 1U, SDL_GPU_SAMPLECOUNT_1, false, true},
        {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskFiltered), "VisibilityBitmaskFiltered",
         visibilityBitmaskOcclusion::visibilityBitmaskTextureFormat, computeSampledUsage, backingWidthPixels,
         backingHeightPixels, 1U, SDL_GPU_SAMPLECOUNT_1, false, true},
        {textureId(PlanetSurfaceTransientTextureIdentifier::RadianceCascadesSceneProxy), "RadianceCascadesSceneProxy",
         radianceCascades::radianceColorTextureFormat, computeSampledUsage, radianceLayout.sceneProxyWidthPixels,
         radianceLayout.sceneProxyHeightPixels, radianceCascades::radianceSceneProxyMipCount, SDL_GPU_SAMPLECOUNT_1,
         false, false},
    };

    if (skyInscatterActive) {
        graph.textures.push_back({textureId(PlanetSurfaceTransientTextureIdentifier::SkyAtmosphereInscatter),
                                  "SkyAtmosphereInscatter", filmicPostProcess::hdrSceneTextureFormat, colorSampledUsage,
                                  inputs.skyLayerWidthPixels, inputs.skyLayerHeightPixels, 1U, SDL_GPU_SAMPLECOUNT_1,
                                  false, true});
    }
    if (inputs.useLinearHdrPipeline) {
        graph.textures.push_back({textureId(PlanetSurfaceTransientTextureIdentifier::CoarseVrsRadiance),
                                  "CoarseVrsRadiance", filmicPostProcess::hdrSceneTextureFormat, colorSampledUsage,
                                  halfWidthPixels, halfHeightPixels, 1U, SDL_GPU_SAMPLECOUNT_1, false, true});
        graph.textures.push_back({textureId(PlanetSurfaceTransientTextureIdentifier::FluidOpaqueColorCopy),
                                  "FluidOpaqueColorCopy", filmicPostProcess::hdrSceneTextureFormat, colorSampledUsage,
                                  halfWidthPixels, halfHeightPixels, 1U, SDL_GPU_SAMPLECOUNT_1, false, true});
        graph.textures.push_back({textureId(PlanetSurfaceTransientTextureIdentifier::FilmicBloomMipZero),
                                  "FilmicBloomMipZero", filmicPostProcess::hdrSceneTextureFormat, bloomMipUsage,
                                  bloomMipZeroWidthPixels, bloomMipZeroHeightPixels, 1U, SDL_GPU_SAMPLECOUNT_1, false,
                                  true});
        if (filmicHdrTransientActive) {
            graph.textures.push_back({textureId(PlanetSurfaceTransientTextureIdentifier::FilmicHdrSceneTarget),
                                      "FilmicHdrSceneTarget", filmicPostProcess::hdrSceneTextureFormat, bloomMipUsage,
                                      backingWidthPixels, backingHeightPixels, 1U, SDL_GPU_SAMPLECOUNT_1, true, false});
        }
    }

    constexpr SDL_GPUBufferUsageFlags computeReadWriteBufferUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUBufferUsageFlags computeAndGraphicsReadBufferUsage =
        computeReadWriteBufferUsage | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    const std::uint32_t backingPixelCount = backingWidthPixels * backingHeightPixels;
    const std::uint32_t softwareVisibilityBufferBytes =
        backingPixelCount * static_cast<std::uint32_t>(sizeof(std::uint64_t));

    graph.buffers = {
        {bufferId(PlanetSurfaceTransientBufferIdentifier::SoftwareVisibilityBuffer), "SoftwareVisibilityBuffer",
         computeReadWriteBufferUsage, softwareVisibilityBufferBytes, false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::HierarchicalDepthScratchA), "HierarchicalDepthScratchA",
         computeReadWriteBufferUsage, hierarchicalDepthScratchABytes, false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::HierarchicalDepthScratchB), "HierarchicalDepthScratchB",
         computeReadWriteBufferUsage, hierarchicalDepthScratchBBytes, false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualShadowDirtyPageWorkList),
         "VirtualShadowDirtyPageWorkList", computeAndGraphicsReadBufferUsage,
         virtualShadowMaps::virtualShadowMaximumDirtyPagesPerFrame *
             static_cast<std::uint32_t>(sizeof(virtualShadowMaps::VirtualShadowDirtyPageJob)),
         false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualShadowPatchPageDrawPairs),
         "VirtualShadowPatchPageDrawPairs", computeAndGraphicsReadBufferUsage,
         virtualShadowMaps::virtualShadowMaximumPatchPageDrawPairs *
             static_cast<std::uint32_t>(sizeof(virtualShadowMaps::VirtualShadowPatchPageDrawPair)),
         false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualTerrainDirtyPageWorkList),
         "VirtualTerrainDirtyPageWorkList", computeReadWriteBufferUsage,
         virtualTerrainTexturing::virtualTerrainMaximumDirtyPagesPerFrame *
             static_cast<std::uint32_t>(sizeof(virtualTerrainTexturing::VirtualTerrainDirtyPageJob)),
         false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::DeferredTileIndirectDraw), "DeferredTileIndirectDraw",
         SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT,
         visibilityBuffer::deferredTileBinCount * visibilityBuffer::deferredIndirectDrawCommandByteSize, false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::DeferredClassifiedTileRecords),
         "DeferredClassifiedTileRecords",
         SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
         visibilityBuffer::deferredTileBinCount * tileCapacityPerBin *
             static_cast<std::uint32_t>(sizeof(std::uint32_t)),
         false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::EpipolarSliceEndpoints), "EpipolarSliceEndpoints",
         computeReadWriteBufferUsage, epipolarGodRays::epipolarSliceCount * 16U, false},
        {bufferId(PlanetSurfaceTransientBufferIdentifier::EpipolarRaymarchWorkList), "EpipolarRaymarchWorkList",
         computeReadWriteBufferUsage,
         epipolarGodRays::epipolarTotalSampleCount * static_cast<std::uint32_t>(sizeof(std::uint32_t)), false},
    };
    if (inputs.hasResolvedSurfaceBuffer) {
        graph.buffers.push_back({bufferId(PlanetSurfaceTransientBufferIdentifier::ResolvedSurfaceBuffer),
                                 "ResolvedSurfaceBuffer", computeAndGraphicsReadBufferUsage,
                                 softwareVisibilityBufferBytes, true});
    }

    const std::vector<std::uint32_t> resolvedSurfaceBufferList =
        inputs.hasResolvedSurfaceBuffer
            ? std::vector<std::uint32_t>{bufferId(PlanetSurfaceTransientBufferIdentifier::ResolvedSurfaceBuffer)}
            : std::vector<std::uint32_t>{};

    using QueueClass = renderGraph::RenderGraphQueueClass;
    using ExternalResource = PlanetSurfaceExternalResourceIdentifier;
    using TextureResource = PlanetSurfaceTransientTextureIdentifier;
    using BufferResource = PlanetSurfaceTransientBufferIdentifier;

    graph.passes = {
        {
            .passIndex = 0U,
            .passName = "BakeAtmosphereTransmittance",
            .queueClass = QueueClass::AsyncCompute,
            .writeExternalResourceIdentifiers = {externalResourceIdentifier(
                ExternalResource::DirectTransmittanceLookup)},
            .allowComputeEncoderBatchMerge = true,
            .eligibleForAuxiliaryAsyncCommandBuffer = true,
        },
        {
            .passIndex = 1U,
            .passName = "BakeAerialPerspectiveFroxels",
            .queueClass = QueueClass::AsyncCompute,
            .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::AerialFroxelLookup)},
            .allowComputeEncoderBatchMerge = true,
            .eligibleForAuxiliaryAsyncCommandBuffer = true,
        },
    };
    if (skyInscatterActive && inputs.enableAsyncComputeOverlap && inputs.enableAuxiliaryAsyncCommandBuffer) {
        graph.passes.push_back({
            .passIndex = 2U,
            .passName = "SkyAtmosphereLayer",
            .writeTextureIdentifiers = {textureId(TextureResource::SkyAtmosphereInscatter)},
            .queueClass = QueueClass::Graphics,
            .eligibleForAuxiliaryAsyncCommandBuffer = true,
        });
    }

    graph.passes.push_back({
        .passIndex = 3U,
        .passName = "HorizonPanoramaSlices",
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::ColumnContextClipmap),
                                            externalResourceIdentifier(ExternalResource::DirectTransmittanceLookup)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::HorizonPanoramaCache)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 4U,
        .passName = "CullOpaqueFluid",
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::HierarchicalDepthPyramid)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::GpuFluidOpaqueCull)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 5U,
        .passName = "ClassifyAdaptiveTerrainRasterQueues",
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::AdaptiveTerrainGeometry)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::AdaptiveTerrainRasterQueues)},
        .allowComputeEncoderBatchMerge = false,
    });
    graph.passes.push_back({
        .passIndex = 6U,
        .passName = "VisibilityRaster",
        .writeTextureIdentifiers = {textureId(TextureResource::VisibilityHardwareDepth)},
        .queueClass = QueueClass::Graphics,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::AdaptiveTerrainGeometry),
                                            externalResourceIdentifier(ExternalResource::AdaptiveTerrainRasterQueues),
                                            externalResourceIdentifier(ExternalResource::GpuFluidOpaqueCull)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityPayloadTexture)},
    });
    graph.passes.push_back({
        .passIndex = 7U,
        .passName = "SoftwareRasterizeVisibility",
        .writeBufferIdentifiers = {bufferId(BufferResource::SoftwareVisibilityBuffer)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::AdaptiveTerrainGeometry),
                                            externalResourceIdentifier(ExternalResource::AdaptiveTerrainRasterQueues)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 8U,
        .passName = "VisibilitySyncDepth",
        .readTextureIdentifiers = {textureId(TextureResource::VisibilityHardwareDepth)},
        .readBufferIdentifiers = {bufferId(BufferResource::SoftwareVisibilityBuffer)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityPayloadTexture),
                                            externalResourceIdentifier(ExternalResource::AdaptiveTerrainRasterQueues)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityPayloadTexture),
                                             externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer)},
        .allowComputeEncoderBatchMerge = false,
    });
    graph.passes.push_back({
        .passIndex = 9U,
        .passName = "BuildHierarchicalDepthPyramid",
        .readBufferIdentifiers = {bufferId(BufferResource::HierarchicalDepthScratchA),
                                  bufferId(BufferResource::HierarchicalDepthScratchB)},
        .writeBufferIdentifiers = {bufferId(BufferResource::HierarchicalDepthScratchA),
                                   bufferId(BufferResource::HierarchicalDepthScratchB)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::HierarchicalDepthPyramid)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 10U,
        .passName = "ResolveVisibilitySurface",
        .writeBufferIdentifiers = resolvedSurfaceBufferList,
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityPayloadTexture),
                                            externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 11U,
        .passName = "VirtualShadowPrepareAndCull",
        .readBufferIdentifiers = {bufferId(BufferResource::VirtualShadowDirtyPageWorkList),
                                  bufferId(BufferResource::VirtualShadowPatchPageDrawPairs)},
        .writeBufferIdentifiers = {bufferId(BufferResource::VirtualShadowDirtyPageWorkList),
                                   bufferId(BufferResource::VirtualShadowPatchPageDrawPairs)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer),
                                            externalResourceIdentifier(ExternalResource::AdaptiveTerrainGeometry)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VirtualShadowPagePool)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 12U,
        .passName = "VirtualShadowRasterize",
        .readBufferIdentifiers = {bufferId(BufferResource::VirtualShadowDirtyPageWorkList),
                                  bufferId(BufferResource::VirtualShadowPatchPageDrawPairs)},
        .queueClass = QueueClass::Graphics,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::AdaptiveTerrainGeometry),
                                            externalResourceIdentifier(ExternalResource::VirtualShadowPagePool)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VirtualShadowPagePool)},
    });
    graph.passes.push_back({
        .passIndex = 13U,
        .passName = "VirtualTerrainTexturing",
        .readBufferIdentifiers =
            inputs.hasResolvedSurfaceBuffer
                ? std::vector<std::uint32_t>{bufferId(BufferResource::ResolvedSurfaceBuffer),
                                             bufferId(BufferResource::VirtualTerrainDirtyPageWorkList)}
                : std::vector<std::uint32_t>{bufferId(BufferResource::VirtualTerrainDirtyPageWorkList)},
        .writeBufferIdentifiers = {bufferId(BufferResource::VirtualTerrainDirtyPageWorkList)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer),
                                            externalResourceIdentifier(ExternalResource::ColumnContextClipmap)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(
            ExternalResource::VirtualTerrainTextureAtlases)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 14U,
        .passName = "ContactShadows",
        .readBufferIdentifiers = resolvedSurfaceBufferList,
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::ContactShadowOutputTexture)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 15U,
        .passName = "ResetDeferredTileClassification",
        .writeBufferIdentifiers = {bufferId(BufferResource::DeferredTileIndirectDraw)},
        .queueClass = QueueClass::AsyncCompute,
        .explicitDependencyPassIndices = {10U},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 16U,
        .passName = "VisibilityBitmaskOcclusionRaw",
        .writeTextureIdentifiers = {textureId(TextureResource::VisibilityBitmaskRaw)},
        .readBufferIdentifiers = resolvedSurfaceBufferList,
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer),
                                            externalResourceIdentifier(ExternalResource::HierarchicalDepthPyramid),
                                            externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 17U,
        .passName = "VisibilityBitmaskOcclusionFilter",
        .readTextureIdentifiers = {textureId(TextureResource::VisibilityBitmaskRaw)},
        .writeTextureIdentifiers = {textureId(TextureResource::VisibilityBitmaskFiltered)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 18U,
        .passName = "RadianceCascadesSceneProxy",
        .writeTextureIdentifiers = {textureId(TextureResource::RadianceCascadesSceneProxy)},
        .readBufferIdentifiers = resolvedSurfaceBufferList,
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer),
                                            externalResourceIdentifier(ExternalResource::HierarchicalDepthPyramid),
                                            externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 19U,
        .passName = "RadianceCascadesTraceAndMerge",
        .readTextureIdentifiers = {textureId(TextureResource::RadianceCascadesSceneProxy)},
        .readBufferIdentifiers = resolvedSurfaceBufferList,
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer),
                                            externalResourceIdentifier(ExternalResource::HierarchicalDepthPyramid)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::RadianceCascadesIrradiance)},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 20U,
        .passName = "ClassifyDeferredShadingTiles",
        .readBufferIdentifiers = resolvedSurfaceBufferList,
        .writeBufferIdentifiers = {bufferId(BufferResource::DeferredTileIndirectDraw),
                                   bufferId(BufferResource::DeferredClassifiedTileRecords)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer),
                                            externalResourceIdentifier(ExternalResource::VirtualTerrainTextureAtlases),
                                            externalResourceIdentifier(ExternalResource::ContactShadowOutputTexture),
                                            externalResourceIdentifier(ExternalResource::AerialFroxelLookup)},
        .allowComputeEncoderBatchMerge = true,
    });

    if (skyInscatterActive && !(inputs.enableAsyncComputeOverlap && inputs.enableAuxiliaryAsyncCommandBuffer)) {
        graph.passes.push_back({
            .passIndex = 21U,
            .passName = "SkyAtmosphereLayer",
            .writeTextureIdentifiers = {textureId(TextureResource::SkyAtmosphereInscatter)},
            .queueClass = QueueClass::Graphics,
        });
    }

    if (inputs.useLinearHdrPipeline) {
        renderGraph::RenderGraphPassNode coarseVariableRatePass{
            .passIndex = 22U,
            .passName = "CoarseVariableRateShading",
            .readTextureIdentifiers = {textureId(TextureResource::VisibilityBitmaskFiltered)},
            .writeTextureIdentifiers = {textureId(TextureResource::CoarseVrsRadiance)},
            .readBufferIdentifiers = {bufferId(BufferResource::DeferredTileIndirectDraw),
                                      bufferId(BufferResource::DeferredClassifiedTileRecords)},
            .queueClass = QueueClass::Graphics,
            .readExternalResourceIdentifiers =
                {externalResourceIdentifier(ExternalResource::VirtualShadowPagePool),
                 externalResourceIdentifier(ExternalResource::VirtualTerrainTextureAtlases),
                 externalResourceIdentifier(ExternalResource::ContactShadowOutputTexture),
                 externalResourceIdentifier(ExternalResource::RadianceCascadesIrradiance),
                 externalResourceIdentifier(ExternalResource::AerialFroxelLookup),
                 externalResourceIdentifier(ExternalResource::DirectTransmittanceLookup)},
        };
        if (inputs.hasResolvedSurfaceBuffer) {
            coarseVariableRatePass.readBufferIdentifiers.push_back(bufferId(BufferResource::ResolvedSurfaceBuffer));
        }
        graph.passes.push_back(std::move(coarseVariableRatePass));
    }

    graph.passes.push_back({
        .passIndex = 23U,
        .passName = "EpipolarGodRaysBuild",
        .writeBufferIdentifiers = {bufferId(BufferResource::EpipolarSliceEndpoints),
                                   bufferId(BufferResource::EpipolarRaymarchWorkList)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::EpipolarScatteringTextures)},
        .explicitDependencyPassIndices = {20U},
        .allowComputeEncoderBatchMerge = true,
    });
    if (inputs.hasAtmosphere) {
        graph.passes.push_back({
            .passIndex = 24U,
            .passName = "VolumetricFogInject",
            .queueClass = QueueClass::AsyncCompute,
            .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::ColumnContextClipmap),
                                                externalResourceIdentifier(ExternalResource::VirtualShadowPagePool),
                                                externalResourceIdentifier(ExternalResource::DirectTransmittanceLookup),
                                                externalResourceIdentifier(
                                                    ExternalResource::RadianceCascadesIrradiance),
                                                externalResourceIdentifier(ExternalResource::HierarchicalDepthPyramid),
                                                externalResourceIdentifier(ExternalResource::VolumetricFogHistory)},
            .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VolumetricFogHistory)},
            .explicitDependencyPassIndices = {20U},
            .allowComputeEncoderBatchMerge = true,
        });
    }
    graph.passes.push_back({
        .passIndex = 25U,
        .passName = "CullTranslucentFluid",
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::HierarchicalDepthPyramid)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::GpuFluidTranslucentCull)},
        .explicitDependencyPassIndices = {23U},
        .allowComputeEncoderBatchMerge = true,
    });
    graph.passes.push_back({
        .passIndex = 26U,
        .passName = "EpipolarGodRaysRaymarchAndInterpolate",
        .readBufferIdentifiers = {bufferId(BufferResource::EpipolarSliceEndpoints),
                                  bufferId(BufferResource::EpipolarRaymarchWorkList)},
        .queueClass = QueueClass::AsyncCompute,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VirtualShadowPagePool),
                                            externalResourceIdentifier(ExternalResource::DirectTransmittanceLookup),
                                            externalResourceIdentifier(ExternalResource::EpipolarScatteringTextures)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::EpipolarScatteringTextures)},
        .allowComputeEncoderBatchMerge = true,
    });

    renderGraph::RenderGraphPassNode deferredCompositePass{
        .passIndex = 27U,
        .passName = "DeferredSurfaceShadingAndSkyComposite",
        .readTextureIdentifiers = {textureId(TextureResource::VisibilityBitmaskFiltered)},
        .writeTextureIdentifiers = {textureId(TextureResource::MainSceneDepthTarget)},
        .readBufferIdentifiers = {bufferId(BufferResource::DeferredTileIndirectDraw),
                                  bufferId(BufferResource::DeferredClassifiedTileRecords)},
        .queueClass = QueueClass::Graphics,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VirtualShadowPagePool),
                                            externalResourceIdentifier(ExternalResource::VirtualTerrainTextureAtlases),
                                            externalResourceIdentifier(ExternalResource::ContactShadowOutputTexture),
                                            externalResourceIdentifier(ExternalResource::RadianceCascadesIrradiance),
                                            externalResourceIdentifier(ExternalResource::AerialFroxelLookup),
                                            externalResourceIdentifier(ExternalResource::HorizonPanoramaCache),
                                            externalResourceIdentifier(ExternalResource::DirectTransmittanceLookup)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
    };
    if (inputs.hasResolvedSurfaceBuffer) {
        deferredCompositePass.readBufferIdentifiers.push_back(bufferId(BufferResource::ResolvedSurfaceBuffer));
    }
    if (inputs.useLinearHdrPipeline) {
        deferredCompositePass.readTextureIdentifiers.push_back(textureId(TextureResource::CoarseVrsRadiance));
    }
    if (skyInscatterActive) {
        deferredCompositePass.readTextureIdentifiers.push_back(textureId(TextureResource::SkyAtmosphereInscatter));
    }
    graph.passes.push_back(std::move(deferredCompositePass));

    if (inputs.hasAtmosphere) {
        graph.passes.push_back({
            .passIndex = 28U,
            .passName = "VolumetricFogIntegrate",
            .queueClass = QueueClass::AsyncCompute,
            .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VolumetricFogHistory)},
            .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VolumetricFogIntegrated)},
            .allowComputeEncoderBatchMerge = true,
        });
    }

    if (inputs.useLinearHdrPipeline) {
        graph.passes.push_back({
            .passIndex = 29U,
            .passName = "TranslucentFluidOpaqueCopy",
            .readTextureIdentifiers = {textureId(TextureResource::MainSceneDepthTarget)},
            .writeTextureIdentifiers = {textureId(TextureResource::FluidOpaqueColorCopy)},
            .queueClass = QueueClass::Graphics,
            .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
        });
        renderGraph::RenderGraphPassNode translucentFluidDrawPass{
            .passIndex = 30U,
            .passName = "TranslucentFluidDraw",
            .readTextureIdentifiers = {textureId(TextureResource::FluidOpaqueColorCopy),
                                       textureId(TextureResource::MainSceneDepthTarget)},
            .writeTextureIdentifiers = {textureId(TextureResource::MainSceneDepthTarget)},
            .queueClass = QueueClass::Graphics,
            .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::GpuFluidTranslucentCull),
                                                externalResourceIdentifier(ExternalResource::AerialFroxelLookup),
                                                externalResourceIdentifier(ExternalResource::DirectTransmittanceLookup),
                                                externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
            .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
        };
        if (inputs.hasAtmosphere) {
            translucentFluidDrawPass.readExternalResourceIdentifiers.push_back(
                externalResourceIdentifier(ExternalResource::VolumetricFogIntegrated));
        }
        graph.passes.push_back(std::move(translucentFluidDrawPass));
    }

    if (inputs.hasAtmosphere) {
        graph.passes.push_back({
            .passIndex = 31U,
            .passName = "VolumetricFogApply",
            .readTextureIdentifiers = {textureId(TextureResource::MainSceneDepthTarget)},
            .queueClass = QueueClass::Graphics,
            .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::VolumetricFogIntegrated),
                                                externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
            .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
        });
    }

    graph.passes.push_back({
        .passIndex = 32U,
        .passName = "EpipolarGodRaysComposite",
        .queueClass = QueueClass::Graphics,
        .readExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::EpipolarScatteringTextures),
                                            externalResourceIdentifier(ExternalResource::VisibilityDepthBuffer),
                                            externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
        .writeExternalResourceIdentifiers = {externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget)},
    });

    if (inputs.useLinearHdrPipeline) {
        if (filmicHdrTransientActive) {
            graph.passes.push_back({
                .passIndex = 33U,
                .passName = "TemporalSuperResolutionResolveAndSharpen",
                .readTextureIdentifiers = {textureId(TextureResource::MainSceneDepthTarget)},
                .writeTextureIdentifiers = {textureId(TextureResource::FilmicHdrSceneTarget)},
                .queueClass = QueueClass::AsyncCompute,
                .readExternalResourceIdentifiers = {externalResourceIdentifier(
                    ExternalResource::ActiveSceneColorTarget)},
                .allowComputeEncoderBatchMerge = false,
            });
        }
        renderGraph::RenderGraphPassNode bloomPass{
            .passIndex = 34U,
            .passName = "FilmicDualKawaseBloom",
            .writeTextureIdentifiers = {textureId(TextureResource::FilmicBloomMipZero)},
            .queueClass = QueueClass::AsyncCompute,
            .allowComputeEncoderBatchMerge = false,
        };
        renderGraph::RenderGraphPassNode filmicCompositePass{
            .passIndex = 35U,
            .passName = "FilmicDisplayComposite",
            .readTextureIdentifiers = {textureId(TextureResource::FilmicBloomMipZero)},
            .queueClass = QueueClass::Graphics,
        };
        if (filmicHdrTransientActive) {
            bloomPass.readTextureIdentifiers.push_back(textureId(TextureResource::FilmicHdrSceneTarget));
            filmicCompositePass.readTextureIdentifiers.push_back(textureId(TextureResource::FilmicHdrSceneTarget));
        } else {
            bloomPass.readExternalResourceIdentifiers.push_back(
                externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget));
            filmicCompositePass.readExternalResourceIdentifiers.push_back(
                externalResourceIdentifier(ExternalResource::ActiveSceneColorTarget));
        }
        graph.passes.push_back(std::move(bloomPass));
        graph.passes.push_back(std::move(filmicCompositePass));
    }

    return graph;
}

bool preparePlanetSurfaceTransientPoolHandles(renderGraph::TransientGpuResourcePool& transientPool,
                                              const PlanetSurfaceRenderGraphTopologyInputs& topologyInputs,
                                              SDL_GPUTexture* mainSceneDepthTarget,
                                              SDL_GPUTexture* filmicHdrSceneTarget,
                                              SDL_GPUBuffer* resolvedSurfaceBuffer,
                                              PlanetSurfaceTransientHandles& handlesOut) noexcept {
    handlesOut = {};
    if (!transientPool.isInitialized() || topologyInputs.backingWidthPixels == 0U ||
        topologyInputs.backingHeightPixels == 0U || mainSceneDepthTarget == nullptr) {
        return false;
    }

    try {
        const std::uint64_t topologyHash = computePlanetSurfaceRenderGraphTopologyHash(topologyInputs);
        renderGraph::ExternalTransientResourceBindings externalBindings{};
        externalBindings.textures.push_back({
            .resourceIdentifier =
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::MainSceneDepthTarget),
            .textureHandle = mainSceneDepthTarget,
        });
        if (topologyInputs.useLinearHdrPipeline && topologyInputs.useTemporalSuperResolution &&
            topologyInputs.hdrSceneSupportsComputeStorageWrite && filmicHdrSceneTarget != nullptr) {
            externalBindings.textures.push_back({
                .resourceIdentifier =
                    toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::FilmicHdrSceneTarget),
                .textureHandle = filmicHdrSceneTarget,
            });
        }
        if (topologyInputs.hasResolvedSurfaceBuffer && resolvedSurfaceBuffer != nullptr) {
            externalBindings.buffers.push_back({
                .resourceIdentifier =
                    toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::ResolvedSurfaceBuffer),
                .bufferHandle = resolvedSurfaceBuffer,
            });
        }

        if (transientPool.matchesCachedTopology(topologyHash, topologyInputs.enableAliasing,
                                                topologyInputs.enableAsyncComputeOverlap)) {
            if (!transientPool.rebindCachedTopology(topologyHash, topologyInputs.enableAliasing, externalBindings,
                                                    topologyInputs.enableAsyncComputeOverlap)) {
                return false;
            }
        } else {
            const renderGraph::RenderGraphDefinition definition =
                buildPlanetSurfaceRenderGraphDefinition(topologyInputs);
            if (!transientPool.prepareForGraph(definition, topologyHash, externalBindings)) {
                return false;
            }
        }

        handlesOut = PlanetSurfaceTransientHandles{
            .visibilityHardwareDepthTexture = transientPool.resolveTexture(
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::VisibilityHardwareDepth)),
            .visibilityBitmaskRawTexture = transientPool.resolveTexture(
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskRaw)),
            .visibilityBitmaskFilteredTexture = transientPool.resolveTexture(
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskFiltered)),
            .radianceCascadesSceneProxyTexture = transientPool.resolveTexture(
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::RadianceCascadesSceneProxy)),
            .skyAtmosphereInscatterTexture = transientPool.resolveTexture(
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::SkyAtmosphereInscatter)),
            .fluidOpaqueColorCopyTexture = transientPool.resolveTexture(
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::FluidOpaqueColorCopy)),
            .filmicBloomMipZeroTexture = transientPool.resolveTexture(
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::FilmicBloomMipZero)),
            .coarseVrsRadianceTexture = transientPool.resolveTexture(
                toTransientResourceIdentifier(PlanetSurfaceTransientTextureIdentifier::CoarseVrsRadiance)),
            .softwareVisibilityBuffer = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::SoftwareVisibilityBuffer)),
            .hierarchicalDepthScratchBufferA = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::HierarchicalDepthScratchA)),
            .hierarchicalDepthScratchBufferB = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::HierarchicalDepthScratchB)),
            .virtualShadowDirtyPageWorkListBuffer = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::VirtualShadowDirtyPageWorkList)),
            .virtualShadowPatchPageDrawPairsBuffer = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::VirtualShadowPatchPageDrawPairs)),
            .virtualTerrainDirtyPageWorkListBuffer = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::VirtualTerrainDirtyPageWorkList)),
            .deferredTileIndirectDrawBuffer = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::DeferredTileIndirectDraw)),
            .deferredClassifiedTileRecordsBuffer = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::DeferredClassifiedTileRecords)),
            .epipolarSliceEndpointsBuffer = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::EpipolarSliceEndpoints)),
            .epipolarRaymarchWorkListBuffer = transientPool.resolveBuffer(
                toTransientResourceIdentifier(PlanetSurfaceTransientBufferIdentifier::EpipolarRaymarchWorkList)),
        };
        return true;
    } catch (...) {
        handlesOut = {};
        return false;
    }
}

} // namespace derivean::render::world
