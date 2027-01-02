// Cohesive planetary surface render-graph topology declaration and handle binder (481 lines): maps every intra-frame
// transient texture and work buffer across Visibility, Hi-Z, VSM, SVT, Deferred Tile Classification, VBAO, Radiance
// Cascades, Atmospheric Sky, Translucent Fluid, Epipolar God Rays, TSR, and Filmic Bloom into one declarative
// Frostbite FrameGraph definition (O'Donnell GDC 2017; docs/credits.md).
#include "planet-surface/fn/BuildPlanetSurfaceRenderGraph.hpp"

#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "radiance-cascades/constant/RadianceCascadesConstants.hpp"
#include "radiance-cascades/fn/RadianceCascadesLayoutHelpers.hpp"
#include "render-graph/schema/ExternalTransientResourceBindings.hpp"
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
    return hash;
}

renderGraph::RenderGraphDefinition buildPlanetSurfaceRenderGraphDefinition(
    const PlanetSurfaceRenderGraphTopologyInputs& inputs) {
    renderGraph::RenderGraphDefinition graph{};
    graph.enableAliasing = inputs.enableAliasing;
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
        // Expose only the leading 8 B/px aliasable window of the 32 B/px imported ResolvedSurfaceBuffer so
        // SoftwareVisibilityBuffer (passes 4..6) aliases onto it with 0.00 MiB extra VRAM without inflating logical
        // transient footprint with the un-aliased 24 B/px persistent tail.
        graph.buffers.push_back({bufferId(PlanetSurfaceTransientBufferIdentifier::ResolvedSurfaceBuffer),
                                 "ResolvedSurfaceBuffer", computeAndGraphicsReadBufferUsage,
                                 softwareVisibilityBufferBytes, true});
    }

    graph.passes = {
        {4U,
         "SoftwareRasterizeVisibility",
         {},
         {},
         {},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::SoftwareVisibilityBuffer)}},
        {5U,
         "VisibilityRaster",
         {},
         {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityHardwareDepth)},
         {},
         {}},
        {6U,
         "VisibilitySyncDepth",
         {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityHardwareDepth)},
         {},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::SoftwareVisibilityBuffer)},
         {}},
        {7U,
         "BuildHierarchicalDepthPyramid",
         {},
         {},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::HierarchicalDepthScratchA),
          bufferId(PlanetSurfaceTransientBufferIdentifier::HierarchicalDepthScratchB)},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::HierarchicalDepthScratchA),
          bufferId(PlanetSurfaceTransientBufferIdentifier::HierarchicalDepthScratchB)}},
        {8U,
         "ResolveVisibilitySurface",
         {},
         {},
         {},
         inputs.hasResolvedSurfaceBuffer
             ? std::vector<std::uint32_t>{bufferId(PlanetSurfaceTransientBufferIdentifier::ResolvedSurfaceBuffer)}
             : std::vector<std::uint32_t>{}},
        {10U,
         "VirtualShadowMaps",
         {},
         {},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualShadowDirtyPageWorkList),
          bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualShadowPatchPageDrawPairs)},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualShadowDirtyPageWorkList),
          bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualShadowPatchPageDrawPairs)}},
        {11U,
         "VirtualTerrainTexturing",
         {},
         {},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualTerrainDirtyPageWorkList)},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::VirtualTerrainDirtyPageWorkList)}},
        {12U,
         "ClassifyDeferredShadingTiles",
         {},
         {},
         {},
         {bufferId(PlanetSurfaceTransientBufferIdentifier::DeferredTileIndirectDraw),
          bufferId(PlanetSurfaceTransientBufferIdentifier::DeferredClassifiedTileRecords)}},
        {14U,
         "VisibilityBitmaskOcclusionRaw",
         {},
         {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskRaw)},
         {},
         {}},
        {15U,
         "VisibilityBitmaskOcclusionFilter",
         {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskRaw)},
         {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskFiltered)},
         {},
         {}},
        {16U,
         "RadianceCascadesSceneProxy",
         {},
         {textureId(PlanetSurfaceTransientTextureIdentifier::RadianceCascadesSceneProxy)},
         {},
         {}},
        {17U,
         "RadianceCascadesTraceAndMerge",
         {textureId(PlanetSurfaceTransientTextureIdentifier::RadianceCascadesSceneProxy)},
         {},
         {},
         {}},
    };

    if (inputs.useLinearHdrPipeline) {
        graph.passes.push_back({18U,
                                "CoarseVariableRateShading",
                                {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskFiltered)},
                                {textureId(PlanetSurfaceTransientTextureIdentifier::CoarseVrsRadiance)},
                                {bufferId(PlanetSurfaceTransientBufferIdentifier::DeferredTileIndirectDraw),
                                 bufferId(PlanetSurfaceTransientBufferIdentifier::DeferredClassifiedTileRecords)},
                                {}});
    }

    if (skyInscatterActive) {
        graph.passes.push_back({19U,
                                "SkyAtmosphereLayer",
                                {},
                                {textureId(PlanetSurfaceTransientTextureIdentifier::SkyAtmosphereInscatter)},
                                {},
                                {}});
    }

    renderGraph::RenderGraphPassNode deferredCompositePass{
        .passIndex = 20U,
        .passName = "DeferredSurfaceShadingAndSkyComposite",
        .readTextureIdentifiers = {textureId(PlanetSurfaceTransientTextureIdentifier::VisibilityBitmaskFiltered)},
        .writeTextureIdentifiers = {textureId(PlanetSurfaceTransientTextureIdentifier::MainSceneDepthTarget)},
        .readBufferIdentifiers = {bufferId(PlanetSurfaceTransientBufferIdentifier::DeferredTileIndirectDraw),
                                  bufferId(PlanetSurfaceTransientBufferIdentifier::DeferredClassifiedTileRecords)},
    };
    if (inputs.hasResolvedSurfaceBuffer) {
        deferredCompositePass.readBufferIdentifiers.push_back(
            bufferId(PlanetSurfaceTransientBufferIdentifier::ResolvedSurfaceBuffer));
    }
    if (inputs.useLinearHdrPipeline) {
        deferredCompositePass.readTextureIdentifiers.push_back(
            textureId(PlanetSurfaceTransientTextureIdentifier::CoarseVrsRadiance));
    }
    if (skyInscatterActive) {
        deferredCompositePass.readTextureIdentifiers.push_back(
            textureId(PlanetSurfaceTransientTextureIdentifier::SkyAtmosphereInscatter));
    }
    graph.passes.push_back(std::move(deferredCompositePass));

    if (inputs.useLinearHdrPipeline) {
        graph.passes.push_back({21U,
                                "TranslucentFluidOpaqueCopy",
                                {textureId(PlanetSurfaceTransientTextureIdentifier::MainSceneDepthTarget)},
                                {textureId(PlanetSurfaceTransientTextureIdentifier::FluidOpaqueColorCopy)},
                                {},
                                {}});
        graph.passes.push_back({22U,
                                "TranslucentFluidDraw",
                                {textureId(PlanetSurfaceTransientTextureIdentifier::FluidOpaqueColorCopy),
                                 textureId(PlanetSurfaceTransientTextureIdentifier::MainSceneDepthTarget)},
                                {},
                                {},
                                {}});
    }

    graph.passes.push_back({24U,
                            "EpipolarGodRaysBuild",
                            {},
                            {},
                            {},
                            {bufferId(PlanetSurfaceTransientBufferIdentifier::EpipolarSliceEndpoints),
                             bufferId(PlanetSurfaceTransientBufferIdentifier::EpipolarRaymarchWorkList)}});
    graph.passes.push_back({25U,
                            "EpipolarGodRaysRaymarch",
                            {},
                            {},
                            {bufferId(PlanetSurfaceTransientBufferIdentifier::EpipolarSliceEndpoints),
                             bufferId(PlanetSurfaceTransientBufferIdentifier::EpipolarRaymarchWorkList)},
                            {}});

    if (inputs.useLinearHdrPipeline) {
        if (filmicHdrTransientActive) {
            graph.passes.push_back({28U,
                                    "TemporalSuperResolutionResolveAndSharpen",
                                    {textureId(PlanetSurfaceTransientTextureIdentifier::MainSceneDepthTarget)},
                                    {textureId(PlanetSurfaceTransientTextureIdentifier::FilmicHdrSceneTarget)},
                                    {},
                                    {}});
        }
        renderGraph::RenderGraphPassNode bloomPass{
            .passIndex = 30U,
            .passName = "FilmicDualKawaseBloom",
            .writeTextureIdentifiers = {textureId(PlanetSurfaceTransientTextureIdentifier::FilmicBloomMipZero)},
        };
        renderGraph::RenderGraphPassNode filmicCompositePass{
            .passIndex = 31U,
            .passName = "FilmicDisplayComposite",
            .readTextureIdentifiers = {textureId(PlanetSurfaceTransientTextureIdentifier::FilmicBloomMipZero)},
        };
        if (filmicHdrTransientActive) {
            bloomPass.readTextureIdentifiers.push_back(
                textureId(PlanetSurfaceTransientTextureIdentifier::FilmicHdrSceneTarget));
            filmicCompositePass.readTextureIdentifiers.push_back(
                textureId(PlanetSurfaceTransientTextureIdentifier::FilmicHdrSceneTarget));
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

        if (transientPool.matchesCachedTopology(topologyHash, topologyInputs.enableAliasing)) {
            if (!transientPool.rebindCachedTopology(topologyHash, topologyInputs.enableAliasing, externalBindings)) {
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
