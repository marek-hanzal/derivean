// Cohesive RAII lifecycle, lazy allocation, idle scratch release, hot/cold split 2x2 world-locked slot scheduling,
// and CPU 64x64 heightfield queries (965 lines; cohesive single owner for LiveMesoSurfaceTilePool slot state,
// generation tracking, and queries). GPU compute pass recording and async readback harvesting live in
// LiveMesoSurfaceTilePoolPasses.cpp.
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"

#include "meso-evolution/fn/CompilePlanetaryMesoTileRecipe.hpp"
#include "meso-evolution/fn/EvaluatePlanetaryOperatorWeights.hpp"
#include "meso-evolution/fn/InspectLiveMesoRecipe.hpp"
#include "meso-evolution/fn/LiveMesoTilePoolGpuHelpers.hpp"
#include "meso-evolution/fn/PlanLiveMesoTileStreaming.hpp"
#include "meso-evolution/fn/SamplePlanetaryMesoSeedGrid.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "predictive-streaming/fn/ResolveSurfaceExplorerStreamingMotion.hpp"
#include "resource/fn/TerrainComputePipelineLoading.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/SpatialMdspanViews.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <format>
#include <limits>
#include <span>

namespace derivean::terrain::meso_evolution {

LiveMesoSurfaceTilePool::~LiveMesoSurfaceTilePool() {
    shutdown();
}

bool LiveMesoSurfaceTilePool::initialize(SDL_GPUDevice* gpuDevice, std::string& errorMessageOut,
                                         AcquireComputePipelineCallback acquireComputePipeline,
                                         void* acquireComputePipelineContext) {
    if (initialized_) {
        return true;
    }
    gpuDevice_ = gpuDevice;
    acquireComputePipeline_ = acquireComputePipeline;
    acquireComputePipelineContext_ = acquireComputePipelineContext;
    ownsComputePipelines_ = (acquireComputePipeline == nullptr);
    if (gpuDevice_ == nullptr) {
        errorMessageOut = "SDL_GPUDevice handle is null for LiveMesoSurfaceTilePool.";
        return false;
    }

    SDL_GPUSamplerCreateInfo linearSamplerInfo{};
    linearSamplerInfo.min_filter = SDL_GPU_FILTER_LINEAR;
    linearSamplerInfo.mag_filter = SDL_GPU_FILTER_LINEAR;
    linearSamplerInfo.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    linearSamplerInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    linearSamplerInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    linearSamplerInfo.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    linearSamplerInfo.max_lod = 0.0f;
    linearClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &linearSamplerInfo);

    SDL_GPUSamplerCreateInfo nearestSamplerInfo = linearSamplerInfo;
    nearestSamplerInfo.min_filter = SDL_GPU_FILTER_NEAREST;
    nearestSamplerInfo.mag_filter = SDL_GPU_FILTER_NEAREST;
    nearestClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &nearestSamplerInfo);

    constexpr SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    fallbackElevationDeltaArray_ = detail::createTexture2dArray(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16_FLOAT, 1U,
                                                                liveMesoTileSlotCount, fallbackUsage);
    fallbackWaterArray_ = detail::createTexture2dArray(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, 1U,
                                                       liveMesoTileSlotCount, fallbackUsage);
    fallbackPrimaryMasksArray_ = detail::createTexture2dArray(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, 1U,
                                                              liveMesoTileSlotCount, fallbackUsage);
    fallbackSecondaryMasksArray_ = detail::createTexture2dArray(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                                1U, liveMesoTileSlotCount, fallbackUsage);
    fallbackTertiaryMasksArray_ = detail::createTexture2dArray(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, 1U,
                                                               liveMesoTileSlotCount, fallbackUsage);

    if (linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr || fallbackElevationDeltaArray_ == nullptr ||
        fallbackWaterArray_ == nullptr || fallbackPrimaryMasksArray_ == nullptr ||
        fallbackSecondaryMasksArray_ == nullptr || fallbackTertiaryMasksArray_ == nullptr) {
        errorMessageOut =
            std::format("Failed to create LiveMesoSurfaceTilePool fallback resources: {}", SDL_GetError());
        shutdown();
        return false;
    }

    initialized_ = true;
    refreshUniforms();
    return true;
}

bool LiveMesoSurfaceTilePool::ensurePlanetaryGpuResourcesInitialized() noexcept {
    if (planetaryResourcesAllocated_) {
        return true;
    }
    if (!initialized_ || gpuDevice_ == nullptr) {
        return false;
    }

    std::string pipelineError;
    // Live planetary tiles consume only physical masks & deltas (never @catalog's 16 MiB legacyMacroMasksTexture_) and
    // lazily allocate/release evolution scratch textures strictly around active tile bakes.
    if (!evolutionPipeline_.initialize(gpuDevice_, pipelineError, false, false, false, acquireComputePipeline_,
                                       acquireComputePipelineContext_)) {
        std::fprintf(stderr, "[live-meso] Evolution pipeline init failed: %s\n", pipelineError.c_str());
        return false;
    }

    const auto resolveComputePipeline =
        [this](const EmbeddedComputePipelineSpecification& specification) noexcept -> SDL_GPUComputePipeline* {
        if (acquireComputePipeline_ != nullptr) {
            return acquireComputePipeline_(acquireComputePipelineContext_, specification);
        }
        return createEmbeddedTerrainComputePipeline(gpuDevice_, specification);
    };

    upsampleSeedPipeline_ = resolveComputePipeline(EmbeddedComputePipelineSpecification{
        .resourcePath = "shader/meso-evolution/UpsampleMesoSeedGrid.comp",
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 2U,
    });
    finalizeSlotPipeline_ = resolveComputePipeline(EmbeddedComputePipelineSpecification{
        .resourcePath = "shader/meso-evolution/FinalizeLiveMesoTileSlot.comp",
        .readWriteStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 5U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 6U,
    });
    applyToClipmapPipeline_ = resolveComputePipeline(EmbeddedComputePipelineSpecification{
        .resourcePath = "shader/meso-evolution/ApplyMesoSurfaceToClipmap.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 5U,
    });

    constexpr SDL_GPUTextureUsageFlags arrayUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    elevationDeltaMetersArray_ = detail::createTexture2dArray(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16_FLOAT, liveMesoElevationDimension, liveMesoTileSlotCount, arrayUsage);
    waterSurfaceElevationArray_ = detail::createTexture2dArray(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, liveMesoMaskDimension, liveMesoTileSlotCount, arrayUsage);
    primaryPhysicalMasksArray_ = detail::createTexture2dArray(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                                              liveMesoMaskDimension, liveMesoTileSlotCount, arrayUsage);
    secondaryPhysicalMasksArray_ = detail::createTexture2dArray(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, liveMesoMaskDimension, liveMesoTileSlotCount, arrayUsage);
    tertiaryPhysicalMasksArray_ = detail::createTexture2dArray(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, liveMesoMaskDimension, liveMesoTileSlotCount, arrayUsage);

    seedElevation128Texture_ = detail::createTexture2d(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT,
                                                       liveMesoSeedGridDimension, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    seedMasks128Texture_ = detail::createTexture2d(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                                   liveMesoSeedGridDimension, SDL_GPU_TEXTUREUSAGE_SAMPLER);

    const SDL_GPUTransferBufferCreateInfo seedTransferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = liveMesoSeedElevationUploadBytes + liveMesoSeedMasksUploadBytes,
        .props = 0U,
    };
    seedUploadTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &seedTransferInfo);

    const SDL_GPUBufferCreateInfo bitmaskGpuInfo{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        .size = liveMesoDirtyBitmaskBufferBytes,
        .props = 0U,
    };
    dirtyClipmapBitmaskGpuBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &bitmaskGpuInfo);

    const SDL_GPUTransferBufferCreateInfo bitmaskTransferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = liveMesoDirtyBitmaskBufferBytes,
        .props = 0U,
    };
    dirtyClipmapBitmaskTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &bitmaskTransferInfo);

    bool slotBuffersReady = true;
    for (LiveMesoCachedTileSlotCold& coldSlot : coldSlots_) {
        if (coldSlot.readbackGpuBuffer == nullptr) {
            const SDL_GPUBufferCreateInfo readbackGpuInfo{
                .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
                .size = liveMesoReadbackBufferBytes,
                .props = 0U,
            };
            coldSlot.readbackGpuBuffer = SDL_CreateGPUBuffer(gpuDevice_, &readbackGpuInfo);
        }
        slotBuffersReady = slotBuffersReady && (coldSlot.readbackGpuBuffer != nullptr);
    }
    bool ringBuffersReady = true;
    for (AsyncReadbackRingSlotCold& ringColdSlot : readbackRingColdSlots_) {
        if (ringColdSlot.downloadTransferBuffer == nullptr) {
            const SDL_GPUTransferBufferCreateInfo readbackTransferInfo{
                .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                .size = liveMesoAsyncReadbackRingBufferBytes,
                .props = 0U,
            };
            ringColdSlot.downloadTransferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice_, &readbackTransferInfo);
        }
        ringBuffersReady = ringBuffersReady && (ringColdSlot.downloadTransferBuffer != nullptr);
    }

    if (upsampleSeedPipeline_ == nullptr || finalizeSlotPipeline_ == nullptr || applyToClipmapPipeline_ == nullptr ||
        elevationDeltaMetersArray_ == nullptr || waterSurfaceElevationArray_ == nullptr ||
        primaryPhysicalMasksArray_ == nullptr || secondaryPhysicalMasksArray_ == nullptr ||
        tertiaryPhysicalMasksArray_ == nullptr || seedElevation128Texture_ == nullptr ||
        seedMasks128Texture_ == nullptr || seedUploadTransferBuffer_ == nullptr ||
        dirtyClipmapBitmaskGpuBuffer_ == nullptr || dirtyClipmapBitmaskTransferBuffer_ == nullptr ||
        !slotBuffersReady || !ringBuffersReady) {
        std::fprintf(stderr, "[live-meso] Failed to allocate planetary tile pool GPU resources: %s\n", SDL_GetError());
        return false;
    }

    // Track exact resident cache array + small staging VRAM (112 MiB 2x2 arrays + 128x128 seed + 3-slot DMA ring).
    const std::size_t elevationDeltaArrayBytes = static_cast<std::size_t>(liveMesoElevationDimension) *
                                                 liveMesoElevationDimension * liveMesoTileSlotCount * 2ULL;
    const std::size_t waterArrayBytes =
        static_cast<std::size_t>(liveMesoMaskDimension) * liveMesoMaskDimension * liveMesoTileSlotCount * 4ULL;
    const std::size_t primaryArrayBytes = waterArrayBytes;
    const std::size_t secondaryArrayBytes = waterArrayBytes * 2ULL;
    const std::size_t tertiaryArrayBytes = waterArrayBytes;
    const std::size_t seed128Bytes =
        (static_cast<std::size_t>(liveMesoSeedElevationUploadBytes) + liveMesoSeedMasksUploadBytes) * 2ULL;
    residentPoolGpuBytes_ =
        elevationDeltaArrayBytes + waterArrayBytes + primaryArrayBytes + secondaryArrayBytes + tertiaryArrayBytes +
        seed128Bytes + static_cast<std::size_t>(liveMesoTileSlotCount) * liveMesoReadbackBufferBytes +
        static_cast<std::size_t>(liveMesoAsyncReadbackRingSlotCount) * liveMesoAsyncReadbackRingBufferBytes +
        static_cast<std::size_t>(liveMesoDirtyBitmaskBufferBytes) * 2ULL;
    refreshAllocatedGpuBytes();
    readbackTelemetry_ = {};
    readbackTelemetry_.asyncReadbackRingSlotCapacity = liveMesoAsyncReadbackRingSlotCount;
    planetaryResourcesAllocated_ = true;
    return true;
}

bool LiveMesoSurfaceTilePool::ensureBakeScratchTexturesAllocated() {
    if (bakeScratchTexturesAllocated_ && evolutionPipeline_.hasScratchTexturesAllocated()) {
        return true;
    }
    if (!planetaryResourcesAllocated_ || gpuDevice_ == nullptr) {
        return false;
    }
    if (upsampledSeedElevationTexture_ == nullptr) {
        upsampledSeedElevationTexture_ =
            detail::createTexture2d(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, liveMesoElevationDimension,
                                    SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE);
    }
    if (upsampledSeedMasksTexture_ == nullptr) {
        upsampledSeedMasksTexture_ =
            detail::createTexture2d(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, liveMesoElevationDimension,
                                    SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE);
    }
    if (upsampledSeedElevationTexture_ == nullptr || upsampledSeedMasksTexture_ == nullptr ||
        !evolutionPipeline_.ensureScratchTexturesAllocated()) {
        std::fprintf(stderr, "[live-meso] Failed to allocate bake scratch textures: %s\n", SDL_GetError());
        releaseIdleBakeScratchTextures();
        return false;
    }
    bakeScratchGpuBytes_ = static_cast<std::size_t>(liveMesoElevationDimension) * liveMesoElevationDimension * 8ULL;
    bakeScratchTexturesAllocated_ = true;
    refreshAllocatedGpuBytes();
    return true;
}

void LiveMesoSurfaceTilePool::releaseIdleBakeScratchTextures() noexcept {
    if (gpuDevice_ != nullptr) {
        detail::releaseGpuTexture(gpuDevice_, upsampledSeedElevationTexture_);
        detail::releaseGpuTexture(gpuDevice_, upsampledSeedMasksTexture_);
    }
    evolutionPipeline_.releaseScratchTextures();
    bakeScratchGpuBytes_ = 0U;
    bakeScratchTexturesAllocated_ = false;
    refreshAllocatedGpuBytes();
}

void LiveMesoSurfaceTilePool::refreshAllocatedGpuBytes() noexcept {
    allocatedGpuBytes_ = residentPoolGpuBytes_ + bakeScratchGpuBytes_ + evolutionPipeline_.allocatedGpuBytes();
}

void LiveMesoSurfaceTilePool::shutdown() noexcept {
    if (gpuDevice_ != nullptr) {
        for (std::uint32_t ringSlotIndex = 0U; ringSlotIndex < liveMesoAsyncReadbackRingSlotCount; ++ringSlotIndex) {
            AsyncReadbackRingSlotHot& ringHotSlot = readbackRingHotSlots_[ringSlotIndex];
            AsyncReadbackRingSlotCold& ringColdSlot = readbackRingColdSlots_[ringSlotIndex];
            if (ringHotSlot.pendingFence != nullptr) {
                SDL_WaitForGPUFences(gpuDevice_, true, &ringHotSlot.pendingFence, 1U);
                SDL_ReleaseGPUFence(gpuDevice_, ringHotSlot.pendingFence);
                ringHotSlot.pendingFence = nullptr;
            }
            detail::releaseGpuTransferBuffer(gpuDevice_, ringColdSlot.downloadTransferBuffer);
            ringColdSlot.entryCount = 0U;
            ringHotSlot.inFlight = false;
        }
        for (std::uint32_t slotIndex = 0U; slotIndex < liveMesoTileSlotCount; ++slotIndex) {
            LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[slotIndex];
            LiveMesoCachedTileSlotCold& coldSlot = coldSlots_[slotIndex];
            detail::releaseGpuBuffer(gpuDevice_, coldSlot.readbackGpuBuffer);
            hotSlot.valid = false;
            hotSlot.hasCompiledRecipe = false;
            hotSlot.hasSubaerialEvolution = false;
            hotSlot.hasCpuElevation = false;
            hotSlot.hasGpuReadback = false;
            hotSlot.bakedInCurrentUnsubmittedFrame = false;
            hotSlot.pendingDownload = false;
            ++hotSlot.activeGeneration;
        }
        detail::releaseGpuTexture(gpuDevice_, elevationDeltaMetersArray_);
        detail::releaseGpuTexture(gpuDevice_, waterSurfaceElevationArray_);
        detail::releaseGpuTexture(gpuDevice_, primaryPhysicalMasksArray_);
        detail::releaseGpuTexture(gpuDevice_, secondaryPhysicalMasksArray_);
        detail::releaseGpuTexture(gpuDevice_, tertiaryPhysicalMasksArray_);
        detail::releaseGpuTexture(gpuDevice_, seedElevation128Texture_);
        detail::releaseGpuTexture(gpuDevice_, seedMasks128Texture_);
        detail::releaseGpuTexture(gpuDevice_, upsampledSeedElevationTexture_);
        detail::releaseGpuTexture(gpuDevice_, upsampledSeedMasksTexture_);
        detail::releaseGpuTransferBuffer(gpuDevice_, seedUploadTransferBuffer_);
        detail::releaseGpuBuffer(gpuDevice_, dirtyClipmapBitmaskGpuBuffer_);
        detail::releaseGpuTransferBuffer(gpuDevice_, dirtyClipmapBitmaskTransferBuffer_);
        if (ownsComputePipelines_) {
            detail::releaseGpuComputePipeline(gpuDevice_, upsampleSeedPipeline_);
            detail::releaseGpuComputePipeline(gpuDevice_, finalizeSlotPipeline_);
            detail::releaseGpuComputePipeline(gpuDevice_, applyToClipmapPipeline_);
        } else {
            upsampleSeedPipeline_ = nullptr;
            finalizeSlotPipeline_ = nullptr;
            applyToClipmapPipeline_ = nullptr;
        }
        detail::releaseGpuTexture(gpuDevice_, fallbackElevationDeltaArray_);
        detail::releaseGpuTexture(gpuDevice_, fallbackWaterArray_);
        detail::releaseGpuTexture(gpuDevice_, fallbackPrimaryMasksArray_);
        detail::releaseGpuTexture(gpuDevice_, fallbackSecondaryMasksArray_);
        detail::releaseGpuTexture(gpuDevice_, fallbackTertiaryMasksArray_);
        detail::releaseGpuSampler(gpuDevice_, linearClampSampler_);
        detail::releaseGpuSampler(gpuDevice_, nearestClampSampler_);
    }
    evolutionPipeline_.shutdown();
    gpuDevice_ = nullptr;
    acquireComputePipeline_ = nullptr;
    acquireComputePipelineContext_ = nullptr;
    ownsComputePipelines_ = true;
    activeQuadrantSlotIndices_.fill(0xFFFFFFFFU);
    residentPoolGpuBytes_ = 0U;
    bakeScratchGpuBytes_ = 0U;
    allocatedGpuBytes_ = 0U;
    pendingTileCount_ = 0U;
    bakedTileCountThisFrame_ = 0U;
    harvestedReadbackSlotMaskSinceUpdate_ = 0U;
    lastBakeMilliseconds_ = 0.0;
    nextReadbackRingSlotIndex_ = 0U;
    readbackTelemetry_ = {};
    initialized_ = false;
    planetaryResourcesAllocated_ = false;
    bakeScratchTexturesAllocated_ = false;
    active_ = false;
    hasActiveChartFrame_ = false;
}

void LiveMesoSurfaceTilePool::invalidateAllTiles() noexcept {
    for (LiveMesoCachedTileSlotHot& hotSlot : hotSlots_) {
        hotSlot.valid = false;
        hotSlot.hasCompiledRecipe = false;
        hotSlot.hasSubaerialEvolution = false;
        hotSlot.hasCpuElevation = false;
        hotSlot.hasGpuReadback = false;
        hotSlot.bakedInCurrentUnsubmittedFrame = false;
        hotSlot.pendingDownload = false;
        ++hotSlot.activeGeneration;
    }
    activeQuadrantSlotIndices_.fill(0xFFFFFFFFU);
    pendingTileCount_ = 0U;
    harvestedReadbackSlotMaskSinceUpdate_ = 0U;
    active_ = false;
    hasActiveChartFrame_ = false;
    refreshUniforms();
}

std::uint32_t LiveMesoSurfaceTilePool::selectEvictionSlot(const LiveMesoTileWindowPlan& windowPlan) const noexcept {
    std::array<PlanetaryMesoTileKey, liveMesoTileSlotCount> slotKeys{};
    std::array<bool, liveMesoTileSlotCount> slotValidFlags{};
    std::array<std::uint64_t, liveMesoTileSlotCount> slotLastUsedFrames{};
    for (std::uint32_t slotIndex = 0U; slotIndex < liveMesoTileSlotCount; ++slotIndex) {
        const LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[slotIndex];
        slotKeys[slotIndex] = hotSlot.tileKey;
        slotValidFlags[slotIndex] = hotSlot.valid;
        slotLastUsedFrames[slotIndex] = hotSlot.lastUsedFrame;
    }
    return selectPredictiveMesoEvictionSlot(slotKeys, slotValidFlags, slotLastUsedFrames, windowPlan);
}

void LiveMesoSurfaceTilePool::seedCpuElevationCacheFromGrid(LiveMesoCachedTileSlotHot& hotSlot,
                                                            LiveMesoCachedTileSlotCold& coldSlot,
                                                            const PlanetaryMesoSeedGrid& seedGrid) const noexcept {
    constexpr std::uint32_t destinationDimension = liveMesoReadbackDimension;
    constexpr std::uint32_t sourceDimension = liveMesoSeedGridDimension;
    const double halfTotalSpan = 0.5 * static_cast<double>(liveMesoTileTotalSpanMeters);
    const double halfSeedSpan = 0.5 * static_cast<double>(liveMesoSeedGridSpanMeters);
    const double seedSpacing = static_cast<double>(liveMesoSeedGridSpacingMeters);
    const bool hasSubaerialEvolution = (seedGrid.summary.subaerialAreaFraction > 0.02F);
    const float fallbackMinimumDeltaMeters = hasSubaerialEvolution ? -14.0F : 0.0F;
    const float fallbackMaximumDeltaMeters = hasSubaerialEvolution ? 8.0F : 0.0F;
    const auto envelopeView = spatialLayout::makeMortonTiledMdspan<spatialLayout::tiledGrid2DTileDimension>(
        std::span<glm::vec4>(coldSlot.cpuElevationEnvelope64x64), destinationDimension, destinationDimension);
    for (std::uint32_t rowIndex = 0U; rowIndex < destinationDimension; ++rowIndex) {
        const double offsetSouth =
            (static_cast<double>(rowIndex) / static_cast<double>(destinationDimension - 1U) - 0.5) * 2.0 *
            halfTotalSpan;
        const double seedRow =
            std::clamp((offsetSouth + halfSeedSpan) / seedSpacing, 0.0, static_cast<double>(sourceDimension - 1U));
        const auto sourceRowIndex = static_cast<std::uint32_t>(std::lround(seedRow));
        for (std::uint32_t columnIndex = 0U; columnIndex < destinationDimension; ++columnIndex) {
            const double offsetEast =
                (static_cast<double>(columnIndex) / static_cast<double>(destinationDimension - 1U) - 0.5) * 2.0 *
                halfTotalSpan;
            const double seedColumn =
                std::clamp((offsetEast + halfSeedSpan) / seedSpacing, 0.0, static_cast<double>(sourceDimension - 1U));
            const auto sourceColumnIndex = static_cast<std::uint32_t>(std::lround(seedColumn));
            const float centerMeters =
                seedGrid.biasedElevationMeters[sourceRowIndex * sourceDimension + sourceColumnIndex] -
                planetaryMesoElevationBiasMeters;
            envelopeView[rowIndex, columnIndex] =
                glm::vec4{fallbackMinimumDeltaMeters, 0.0F, fallbackMaximumDeltaMeters, centerMeters};
        }
    }
    hotSlot.hasCpuElevation = true;
    hotSlot.hasGpuReadback = false;
}

LiveMesoTilePoolFrameResult LiveMesoSurfaceTilePool::updateAndBakeFrame(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters, bool allowProgressiveStreaming,
    core::WorkQueue* workQueue, bool deferTileBakeThisFrame) {
    LiveMesoTilePoolFrameResult result{};
    bakedTileCountThisFrame_ = 0U;
    if (!initialized_ || commandBuffer == nullptr) {
        return result;
    }

    // Gate on full geological process fields (matching StratifiedContinuum & AuthoritativeColumnHorizonStack) so
    // synthetic uniform optical calibration slabs run pure optical laws while all live planets run full Meso evolution.
    if (!engine::surfaceExplorer::isPlanetarySurfaceTerrainEligible(&relief) ||
        !relief.planetaryCells->processFields.valid) {
        if (planetaryResourcesAllocated_) {
            pollCompletedReadbacks();
            if (bakeScratchTexturesAllocated_) {
                releaseIdleBakeScratchTextures();
            }
        }
        if (active_) {
            active_ = false;
            pendingTileCount_ = 0U;
            refreshUniforms();
            result.poolChangedThisFrame = true;
        }
        return result;
    }

    if (!ensurePlanetaryGpuResourcesInitialized()) {
        return result;
    }

    pollCompletedReadbacks();
    ++frameCounter_;

    activeChartUp_ = explorer.up;
    activeChartEast_ = explorer.east;
    activeChartSouth_ = explorer.south;
    activePlanetRadiusMeters_ = planetRadiusMeters;
    hasActiveChartFrame_ = (planetRadiusMeters > 1.0);

    const std::uint64_t frameHash =
        hashPlanetaryChartFrame(explorer.up, explorer.east, explorer.south, planetRadiusMeters);
    const std::uint64_t planetSeed = relief.planetaryCells->planetSeed;
    const std::uint64_t matterRevision = relief.planetaryCells->sourceMatterRevision;
    const engine::predictiveStreaming::PredictiveStreamingMotion streamingMotion =
        engine::predictiveStreaming::resolveSurfaceExplorerStreamingMotion(explorer);
    const LiveMesoTileWindowPlan windowPlan =
        planLiveMesoTileWindow(explorer.chartMeters, streamingMotion, planetSeed, matterRevision, frameHash);
    const std::int32_t splitEast = windowPlan.splitEastIndex;
    const std::int32_t splitSouth = windowPlan.splitSouthIndex;
    const std::array<PlanetaryMesoTileKey, 4U>& desiredKeys = windowPlan.desiredKeys;

    const bool splitChanged = (!active_ || splitEast != activeSplitEastIndex_ || splitSouth != activeSplitSouthIndex_);
    activeSplitEastIndex_ = splitEast;
    activeSplitSouthIndex_ = splitSouth;

    std::array<std::uint32_t, 4U> previousQuadrantSlots = activeQuadrantSlotIndices_;
    std::array<std::uint32_t, 4U> missingQuadrants{};
    std::uint32_t missingCount = 0U;
    for (std::uint32_t quadrantIndex = 0U; quadrantIndex < 4U; ++quadrantIndex) {
        std::uint32_t foundSlot = 0xFFFFFFFFU;
        for (std::uint32_t slotIndex = 0U; slotIndex < liveMesoTileSlotCount; ++slotIndex) {
            if (hotSlots_[slotIndex].valid && hotSlots_[slotIndex].tileKey == desiredKeys[quadrantIndex]) {
                foundSlot = slotIndex;
                hotSlots_[slotIndex].lastUsedFrame = frameCounter_;
                break;
            }
        }
        activeQuadrantSlotIndices_[quadrantIndex] = foundSlot;
        if (foundSlot == 0xFFFFFFFFU) {
            missingQuadrants[missingCount++] = quadrantIndex;
        }
    }

    // Prioritize the observer's tile first, then forward-path quadrants along the asymmetric velocity+view ellipsoid.
    sortMissingMesoQuadrantsByPredictivePriority(std::span<std::uint32_t>(missingQuadrants.data(), missingCount),
                                                 windowPlan);

    const std::int32_t observerTileEast = windowPlan.observerTileEastIndex;
    const std::int32_t observerTileSouth = windowPlan.observerTileSouthIndex;
    // When a 10 km tile split or 16.4 km chart reanchor shifts the active 2x2 window, bake all newly required
    // quadrants on the same frame so distant terrain never flickers to zero Meso delta for 1-4 frames.
    const bool immediateFullWindowBake = splitChanged || (missingCount >= 4U);
    const std::uint32_t bakeBudget =
        deferTileBakeThisFrame ? 0U : ((allowProgressiveStreaming && !immediateFullWindowBake) ? 1U : missingCount);
    const auto* stratigraphyState = (relief.planetaryCells->processFields.sourceColumns != nullptr)
                                        ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
                                        : nullptr;

    bool anySubaerialTileBakedThisFrame = false;
    for (std::uint32_t itemIndex = 0U; itemIndex < std::min(bakeBudget, missingCount); ++itemIndex) {
        const std::uint32_t quadrantIndex = missingQuadrants[itemIndex];
        const PlanetaryMesoTileKey& tileKey = desiredKeys[quadrantIndex];
        const std::uint32_t targetSlot = selectEvictionSlot(windowPlan);
        const auto startClock = std::chrono::steady_clock::now();
        const PlanetaryMesoSeedGrid seedGrid =
            samplePlanetaryMesoSeedGrid(tileKey, explorer, relief, planetRadiusMeters, stratigraphyState, workQueue);
        const MesoEvolutionRecipe recipe = compilePlanetaryMesoTileRecipe(seedGrid.summary, tileKey);
        const bool hasSubaerialEvolution =
            recipe.tectonicUpliftAndFault.weight > 0.0F || recipe.hydraulicErosionAndAlluvial.weight > 0.0F ||
            recipe.thermalTalus.weight > 0.0F || recipe.glacialTrough.weight > 0.0F ||
            recipe.aeolianTransport.weight > 0.0F || recipe.coastalAbrasionAndDrift.weight > 0.0F ||
            recipe.effusiveFlowAndTephra.weight > 0.0F || recipe.karstDissolution.weight > 0.0F ||
            recipe.massWastingLandslide.weight > 0.0F || recipe.freezeThawAndExfoliation.weight > 0.0F;

        LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[targetSlot];
        LiveMesoCachedTileSlotCold& coldSlot = coldSlots_[targetSlot];
        if (hasSubaerialEvolution) {
            if (!evolutionPipeline_.uploadOperatorWeightMaps(commandBuffer, seedGrid.operatorWeightsARgba8,
                                                             seedGrid.operatorWeightsBRgba8,
                                                             seedGrid.operatorWeightsCRgba8) ||
                !uploadAndBakeTileIntoSlot(commandBuffer, targetSlot, seedGrid, recipe)) {
                continue;
            }
            hotSlot.bakedInCurrentUnsubmittedFrame = true;
            hotSlot.pendingDownload = false;
            anySubaerialTileBakedThisFrame = true;
        } else {
            // Pure submerged abyssal tile: zero subaerial Meso operators active -> zero GPU bake & zero clipmap churn!
            hotSlot.bakedInCurrentUnsubmittedFrame = false;
            hotSlot.pendingDownload = false;
        }
        const auto endClock = std::chrono::steady_clock::now();
        lastBakeMilliseconds_ = std::chrono::duration<double, std::milli>(endClock - startClock).count();

        hotSlot.tileKey = tileKey;
        coldSlot.compiledRecipe = recipe;
        coldSlot.physicalSummary = seedGrid.summary;
        coldSlot.operatorWeightsARgba8 = seedGrid.operatorWeightsARgba8;
        coldSlot.operatorWeightsBRgba8 = seedGrid.operatorWeightsBRgba8;
        coldSlot.operatorWeightsCRgba8 = seedGrid.operatorWeightsCRgba8;
        coldSlot.hasOperatorWeightMaps = !seedGrid.operatorWeightsARgba8.empty();
        hotSlot.hasCompiledRecipe = true;
        hotSlot.lastUsedFrame = frameCounter_;
        hotSlot.valid = true;
        hotSlot.hasSubaerialEvolution = hasSubaerialEvolution;
        ++hotSlot.activeGeneration;
        seedCpuElevationCacheFromGrid(hotSlot, coldSlot, seedGrid);
        activeQuadrantSlotIndices_[quadrantIndex] = targetSlot;
        ++bakedTileCountThisFrame_;

        if (hasSubaerialEvolution && tileKey.tileEastIndex == observerTileEast &&
            tileKey.tileSouthIndex == observerTileSouth) {
            result.localObserverTileBakedThisFrame = true;
        }
    }

    pendingTileCount_ = (missingCount > bakedTileCountThisFrame_) ? (missingCount - bakedTileCountThisFrame_) : 0U;
    active_ = true;
    const std::uint32_t previousValidMask = cachedUniforms_.poolFlagsAndDimensions.x;
    refreshUniforms();
    const std::uint32_t currentValidMask = cachedUniforms_.poolFlagsAndDimensions.x;

    const std::uint32_t harvestedMask = harvestedReadbackSlotMaskSinceUpdate_;
    harvestedReadbackSlotMaskSinceUpdate_ = 0U;
    if (harvestedMask != 0U) {
        for (std::uint32_t quadrantIndex = 0U; quadrantIndex < 4U; ++quadrantIndex) {
            const std::uint32_t slotIndex = activeQuadrantSlotIndices_[quadrantIndex];
            if (slotIndex < liveMesoTileSlotCount && (harvestedMask & (1U << slotIndex)) != 0U &&
                hotSlots_[slotIndex].valid && hotSlots_[slotIndex].hasSubaerialEvolution) {
                result.anyReadbackHarvestedThisFrame = true;
                if (hotSlots_[slotIndex].tileKey.tileEastIndex == observerTileEast &&
                    hotSlots_[slotIndex].tileKey.tileSouthIndex == observerTileSouth) {
                    result.localObserverReadbackHarvestedThisFrame = true;
                }
            }
        }
    }

    result.active = (currentValidMask != 0U);
    result.bakedTileCountThisFrame = bakedTileCountThisFrame_;
    result.poolChangedThisFrame =
        anySubaerialTileBakedThisFrame || ((currentValidMask != 0U || previousValidMask != 0U) &&
                                           (splitChanged || currentValidMask != previousValidMask ||
                                            previousQuadrantSlots != activeQuadrantSlotIndices_));
    return result;
}

void LiveMesoSurfaceTilePool::refreshUniforms() noexcept {
    std::uint32_t validMask = 0U;
    glm::uvec4 layerIndices{0U, 0U, 0U, 0U};
    for (std::uint32_t quadrantIndex = 0U; quadrantIndex < 4U; ++quadrantIndex) {
        const std::uint32_t slotIndex = activeQuadrantSlotIndices_[quadrantIndex];
        if (active_ && planetaryResourcesAllocated_ && slotIndex < liveMesoTileSlotCount &&
            hotSlots_[slotIndex].valid && hotSlots_[slotIndex].hasSubaerialEvolution) {
            validMask |= (1U << quadrantIndex);
            layerIndices[static_cast<int>(quadrantIndex)] = slotIndex;
        }
    }

    cachedUniforms_ = MesoTilePoolUniforms{
        .splitOriginAndSpans =
            {
                static_cast<float>(activeSplitEastIndex_) * liveMesoTileInnerSpanMeters,
                static_cast<float>(activeSplitSouthIndex_) * liveMesoTileInnerSpanMeters,
                liveMesoTileInnerSpanMeters,
                liveMesoTileTotalSpanMeters,
            },
        .blendWidthsSpacingAndActive =
            {
                liveMesoTileCrossBlendHalfWidthMeters,
                liveMesoPoolOuterFadeWidthMeters,
                liveMesoTileTotalSpanMeters / static_cast<float>(liveMesoElevationDimension - 1U),
                (validMask != 0U) ? 1.0F : 0.0F,
            },
        .quadrantLayerIndices = layerIndices,
        .poolFlagsAndDimensions =
            {
                validMask,
                0U,
                liveMesoElevationDimension,
                liveMesoMaskDimension,
            },
    };
}

LiveMesoSurfaceTilePoolBindings LiveMesoSurfaceTilePool::bindings() const noexcept {
    const bool useLiveArrays =
        active_ && planetaryResourcesAllocated_ && (cachedUniforms_.poolFlagsAndDimensions.x != 0U);
    std::uint32_t validSlotCount = 0U;
    for (const LiveMesoCachedTileSlotHot& hotSlot : hotSlots_) {
        if (hotSlot.valid) {
            ++validSlotCount;
        }
    }
    return LiveMesoSurfaceTilePoolBindings{
        .elevationDeltaMetersArray = useLiveArrays ? elevationDeltaMetersArray_ : fallbackElevationDeltaArray_,
        .waterSurfaceElevationArray = useLiveArrays ? waterSurfaceElevationArray_ : fallbackWaterArray_,
        .primaryPhysicalMasksArray = useLiveArrays ? primaryPhysicalMasksArray_ : fallbackPrimaryMasksArray_,
        .secondaryPhysicalMasksArray = useLiveArrays ? secondaryPhysicalMasksArray_ : fallbackSecondaryMasksArray_,
        .tertiaryPhysicalMasksArray = useLiveArrays ? tertiaryPhysicalMasksArray_ : fallbackTertiaryMasksArray_,
        .linearClampSampler = linearClampSampler_,
        .uniforms = cachedUniforms_,
        .allocatedGpuBytes = allocatedGpuBytes_,
        .cachedValidTileCount = validSlotCount,
        .bakedTileCountThisFrame = bakedTileCountThisFrame_,
        .lastBakeMilliseconds = lastBakeMilliseconds_,
        .active = useLiveArrays,
    };
}

bool LiveMesoSurfaceTilePool::sampleCpuEnvelopeChannel(double chartEastMeters, double chartSouthMeters,
                                                       int channelIndex, double& valueOut) const noexcept {
    if (!active_ || !planetaryResourcesAllocated_) {
        return false;
    }
    const double innerSpan = static_cast<double>(liveMesoTileInnerSpanMeters);
    const double totalSpan = static_cast<double>(liveMesoTileTotalSpanMeters);
    const double splitOriginEast = static_cast<double>(activeSplitEastIndex_) * innerSpan;
    const double splitOriginSouth = static_cast<double>(activeSplitSouthIndex_) * innerSpan;
    const double relativeEast = chartEastMeters - splitOriginEast;
    const double relativeSouth = chartSouthMeters - splitOriginSouth;
    if (std::abs(relativeEast) >= innerSpan || std::abs(relativeSouth) >= innerSpan) {
        return false;
    }
    const auto smoothstepDouble = [](double lowEdge, double highEdge, double scalar) noexcept -> double {
        const double fraction = std::clamp((scalar - lowEdge) / std::max(highEdge - lowEdge, 1.0e-6), 0.0, 1.0);
        return fraction * fraction * (3.0 - 2.0 * fraction);
    };
    const double halfBlendMeters = static_cast<double>(liveMesoTileCrossBlendHalfWidthMeters);
    const double outerFadeMeters = static_cast<double>(liveMesoPoolOuterFadeWidthMeters);
    std::array<bool, 4U> validQuadrantFlags{};
    for (std::uint32_t quadrantIndex = 0U; quadrantIndex < 4U; ++quadrantIndex) {
        const std::uint32_t slotIndex = activeQuadrantSlotIndices_[quadrantIndex];
        validQuadrantFlags[quadrantIndex] =
            (slotIndex < liveMesoTileSlotCount && hotSlots_[slotIndex].valid && hotSlots_[slotIndex].hasCpuElevation);
    }
    double envelopeFade = smoothstepDouble(0.0, outerFadeMeters, innerSpan - std::abs(relativeEast)) *
                          smoothstepDouble(0.0, outerFadeMeters, innerSpan - std::abs(relativeSouth));
    if (!validQuadrantFlags[0U]) {
        envelopeFade *= smoothstepDouble(0.0, outerFadeMeters, std::max(relativeEast, relativeSouth));
    }
    if (!validQuadrantFlags[1U]) {
        envelopeFade *= smoothstepDouble(0.0, outerFadeMeters, std::max(-relativeEast, relativeSouth));
    }
    if (!validQuadrantFlags[2U]) {
        envelopeFade *= smoothstepDouble(0.0, outerFadeMeters, std::max(relativeEast, -relativeSouth));
    }
    if (!validQuadrantFlags[3U]) {
        envelopeFade *= smoothstepDouble(0.0, outerFadeMeters, std::max(-relativeEast, -relativeSouth));
    }

    const double eastRamp = smoothstepDouble(-halfBlendMeters, halfBlendMeters, relativeEast);
    const double southRamp = smoothstepDouble(-halfBlendMeters, halfBlendMeters, relativeSouth);
    const std::array<double, 4U> rawWeights{
        validQuadrantFlags[0U] ? ((1.0 - eastRamp) * (1.0 - southRamp)) : 0.0,
        validQuadrantFlags[1U] ? (eastRamp * (1.0 - southRamp)) : 0.0,
        validQuadrantFlags[2U] ? ((1.0 - eastRamp) * southRamp) : 0.0,
        validQuadrantFlags[3U] ? (eastRamp * southRamp) : 0.0,
    };
    const double weightSum = rawWeights[0U] + rawWeights[1U] + rawWeights[2U] + rawWeights[3U];
    if (weightSum <= 1.0e-5) {
        return false;
    }

    double blendedValue = 0.0;
    for (std::uint32_t quadrantIndex = 0U; quadrantIndex < 4U; ++quadrantIndex) {
        const double normalizedWeight = rawWeights[quadrantIndex] / weightSum;
        if (normalizedWeight <= 1.0e-5) {
            continue;
        }
        const std::uint32_t slotIndex = activeQuadrantSlotIndices_[quadrantIndex];
        const LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[slotIndex];
        const LiveMesoCachedTileSlotCold& coldSlot = coldSlots_[slotIndex];
        const glm::dvec2 center =
            computePlanetaryMesoTileCenterChartMeters(hotSlot.tileKey.tileEastIndex, hotSlot.tileKey.tileSouthIndex);
        const double normalizedEast = std::clamp((chartEastMeters - center.x) / totalSpan + 0.5, 0.0, 1.0);
        const double normalizedSouth = std::clamp((chartSouthMeters - center.y) / totalSpan + 0.5, 0.0, 1.0);
        const double continuousEast = normalizedEast * static_cast<double>(liveMesoReadbackDimension - 1U);
        const double continuousSouth = normalizedSouth * static_cast<double>(liveMesoReadbackDimension - 1U);
        const auto eastIndexLow = static_cast<std::uint32_t>(std::floor(continuousEast));
        const auto southIndexLow = static_cast<std::uint32_t>(std::floor(continuousSouth));
        const std::uint32_t eastIndexHigh = std::min(eastIndexLow + 1U, liveMesoReadbackDimension - 1U);
        const std::uint32_t southIndexHigh = std::min(southIndexLow + 1U, liveMesoReadbackDimension - 1U);
        const double eastFraction = continuousEast - static_cast<double>(eastIndexLow);
        const double southFraction = continuousSouth - static_cast<double>(southIndexLow);
        const auto envelopeView = spatialLayout::makeMortonTiledMdspan<spatialLayout::tiledGrid2DTileDimension>(
            std::span<const glm::vec4>(coldSlot.cpuElevationEnvelope64x64), liveMesoReadbackDimension,
            liveMesoReadbackDimension);
        const auto sampleAt = [&](std::uint32_t columnIndex, std::uint32_t rowIndex) noexcept -> double {
            return static_cast<double>(envelopeView[rowIndex, columnIndex][channelIndex]);
        };
        const double northBlend = sampleAt(eastIndexLow, southIndexLow) * (1.0 - eastFraction) +
                                  sampleAt(eastIndexHigh, southIndexLow) * eastFraction;
        const double southBlend = sampleAt(eastIndexLow, southIndexHigh) * (1.0 - eastFraction) +
                                  sampleAt(eastIndexHigh, southIndexHigh) * eastFraction;
        blendedValue += (northBlend * (1.0 - southFraction) + southBlend * southFraction) * normalizedWeight;
    }
    // Match GPU SampleLiveMesoTilePool outer 1,024 m perimeter fade on delta channels (0, 1, 2).
    valueOut = (channelIndex != 3) ? (blendedValue * envelopeFade) : blendedValue;
    return std::isfinite(valueOut);
}

bool LiveMesoSurfaceTilePool::sampleGroundElevationMeters(double chartEastMeters, double chartSouthMeters,
                                                          double& elevationMetersOut) const noexcept {
    return sampleCpuEnvelopeChannel(chartEastMeters, chartSouthMeters, 3, elevationMetersOut);
}

bool LiveMesoSurfaceTilePool::sampleGroundElevationDeltaMeters(double chartEastMeters, double chartSouthMeters,
                                                               double& elevationDeltaMetersOut) const noexcept {
    return sampleCpuEnvelopeChannel(chartEastMeters, chartSouthMeters, 1, elevationDeltaMetersOut);
}

bool LiveMesoSurfaceTilePool::sampleGroundElevationDeltaAtDirectionMeters(
    const glm::dvec3& unitDirection, double& elevationDeltaMetersOut) const noexcept {
    if (!active_ || !planetaryResourcesAllocated_ || !hasActiveChartFrame_ || !(activePlanetRadiusMeters_ > 1.0)) {
        return false;
    }
    const double upProjection = glm::dot(unitDirection, activeChartUp_);
    if (!(upProjection > 0.99)) {
        return false;
    }
    const double chartScale = activePlanetRadiusMeters_ / upProjection;
    const double chartEastMeters = glm::dot(unitDirection, activeChartEast_) * chartScale;
    const double chartSouthMeters = glm::dot(unitDirection, activeChartSouth_) * chartScale;
    return sampleGroundElevationDeltaMeters(chartEastMeters, chartSouthMeters, elevationDeltaMetersOut);
}

bool LiveMesoSurfaceTilePool::queryGroundElevationDeltaEnvelopeMeters(
    double minimumEastMeters, double maximumEastMeters, double minimumSouthMeters, double maximumSouthMeters,
    double& minimumDeltaMetersOut, double& maximumDeltaMetersOut) const noexcept {
    if (!active_ || !planetaryResourcesAllocated_) {
        return false;
    }
    const double totalSpan = static_cast<double>(liveMesoTileTotalSpanMeters);
    const double halfTotalSpan = 0.5 * totalSpan;
    double minimumDelta = std::numeric_limits<double>::max();
    double maximumDelta = std::numeric_limits<double>::lowest();
    bool foundAny = false;

    for (std::uint32_t quadrantIndex = 0U; quadrantIndex < 4U; ++quadrantIndex) {
        const std::uint32_t slotIndex = activeQuadrantSlotIndices_[quadrantIndex];
        if (slotIndex >= liveMesoTileSlotCount || !hotSlots_[slotIndex].valid ||
            !hotSlots_[slotIndex].hasSubaerialEvolution || !hotSlots_[slotIndex].hasCpuElevation) {
            continue;
        }
        const LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[slotIndex];
        const glm::dvec2 center =
            computePlanetaryMesoTileCenterChartMeters(hotSlot.tileKey.tileEastIndex, hotSlot.tileKey.tileSouthIndex);
        if (maximumEastMeters < center.x - halfTotalSpan || minimumEastMeters > center.x + halfTotalSpan ||
            maximumSouthMeters < center.y - halfTotalSpan || minimumSouthMeters > center.y + halfTotalSpan) {
            continue;
        }
        const LiveMesoCachedTileSlotCold& coldSlot = coldSlots_[slotIndex];
        const double normalizedMinimumEast = std::clamp((minimumEastMeters - center.x) / totalSpan + 0.5, 0.0, 1.0);
        const double normalizedMaximumEast = std::clamp((maximumEastMeters - center.x) / totalSpan + 0.5, 0.0, 1.0);
        const double normalizedMinimumSouth = std::clamp((minimumSouthMeters - center.y) / totalSpan + 0.5, 0.0, 1.0);
        const double normalizedMaximumSouth = std::clamp((maximumSouthMeters - center.y) / totalSpan + 0.5, 0.0, 1.0);
        const double maximumGridIndex = static_cast<double>(liveMesoReadbackDimension - 1U);
        const auto minimumColumnIndex = static_cast<std::uint32_t>(
            std::clamp<std::int32_t>(static_cast<std::int32_t>(std::floor(normalizedMinimumEast * maximumGridIndex)), 0,
                                     static_cast<std::int32_t>(liveMesoReadbackDimension - 1U)));
        const auto maximumColumnIndex = static_cast<std::uint32_t>(
            std::clamp<std::int32_t>(static_cast<std::int32_t>(std::ceil(normalizedMaximumEast * maximumGridIndex)), 0,
                                     static_cast<std::int32_t>(liveMesoReadbackDimension - 1U)));
        const auto minimumRowIndex = static_cast<std::uint32_t>(
            std::clamp<std::int32_t>(static_cast<std::int32_t>(std::floor(normalizedMinimumSouth * maximumGridIndex)),
                                     0, static_cast<std::int32_t>(liveMesoReadbackDimension - 1U)));
        const auto maximumRowIndex = static_cast<std::uint32_t>(
            std::clamp<std::int32_t>(static_cast<std::int32_t>(std::ceil(normalizedMaximumSouth * maximumGridIndex)), 0,
                                     static_cast<std::int32_t>(liveMesoReadbackDimension - 1U)));
        const double paddingMeters = hotSlot.hasGpuReadback ? 2.5 : 0.0;
        const std::uint32_t startTileRow = minimumRowIndex >> 3U;
        const std::uint32_t endTileRow = maximumRowIndex >> 3U;
        const std::uint32_t startTileColumn = minimumColumnIndex >> 3U;
        const std::uint32_t endTileColumn = maximumColumnIndex >> 3U;
        for (std::uint32_t tileRow = startTileRow; tileRow <= endTileRow; ++tileRow) {
            const std::uint32_t mortonTileRowBits =
                static_cast<std::uint32_t>(spatialLayout::morton2DDilatedNibbleTable[tileRow]) << 1U;
            const std::uint32_t localStartRow = (tileRow == startTileRow) ? (minimumRowIndex & 7U) : 0U;
            const std::uint32_t localEndRow = (tileRow == endTileRow) ? (maximumRowIndex & 7U) : 7U;
            for (std::uint32_t tileColumn = startTileColumn; tileColumn <= endTileColumn; ++tileColumn) {
                const std::uint32_t tileBaseOffset =
                    (mortonTileRowBits | spatialLayout::morton2DDilatedNibbleTable[tileColumn]) << 6U;
                const std::uint32_t localStartColumn = (tileColumn == startTileColumn) ? (minimumColumnIndex & 7U) : 0U;
                const std::uint32_t localEndColumn = (tileColumn == endTileColumn) ? (maximumColumnIndex & 7U) : 7U;
                for (std::uint32_t localRow = localStartRow; localRow <= localEndRow; ++localRow) {
                    const std::uint32_t rowBaseOffset = tileBaseOffset | (localRow << 3U);
                    for (std::uint32_t localColumn = localStartColumn; localColumn <= localEndColumn; ++localColumn) {
                        const glm::vec4 envelope = coldSlot.cpuElevationEnvelope64x64[rowBaseOffset | localColumn];
                        if (std::isfinite(envelope.x) && std::isfinite(envelope.z)) {
                            minimumDelta = std::min(minimumDelta, static_cast<double>(envelope.x) - paddingMeters);
                            maximumDelta = std::max(maximumDelta, static_cast<double>(envelope.z) + paddingMeters);
                            foundAny = true;
                        }
                    }
                }
            }
        }
    }
    if (!foundAny) {
        return false;
    }
    minimumDeltaMetersOut = minimumDelta;
    maximumDeltaMetersOut = maximumDelta;
    return true;
}

bool LiveMesoSurfaceTilePool::inspectPoint(double chartEastMeters, double chartSouthMeters,
                                           engine::surfaceInspection::LiveMesoInspectionSample& sampleOut) const {
    sampleOut = {};
    const double innerSpan = static_cast<double>(liveMesoTileInnerSpanMeters);
    const auto tileEast = static_cast<std::int32_t>(std::floor(chartEastMeters / innerSpan));
    const auto tileSouth = static_cast<std::int32_t>(std::floor(chartSouthMeters / innerSpan));
    sampleOut.tileEastIndex = tileEast;
    sampleOut.tileSouthIndex = tileSouth;
    sampleOut.status = engine::surfaceInspection::MesoTileInspectionStatus::OutsideActivePool;
    if (!active_ || !planetaryResourcesAllocated_) {
        return false;
    }

    for (std::uint32_t quadrantIndex = 0U; quadrantIndex < 4U; ++quadrantIndex) {
        const std::uint32_t slotIndex = activeQuadrantSlotIndices_[quadrantIndex];
        if (slotIndex >= liveMesoTileSlotCount || !hotSlots_[slotIndex].valid ||
            !hotSlots_[slotIndex].hasCpuElevation) {
            continue;
        }
        const LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[slotIndex];
        if (hotSlot.tileKey.tileEastIndex != tileEast || hotSlot.tileKey.tileSouthIndex != tileSouth) {
            continue;
        }

        double evolvedElevationMeters = 0.0;
        double elevationDeltaMeters = 0.0;
        if (!sampleCpuEnvelopeChannel(chartEastMeters, chartSouthMeters, 3, evolvedElevationMeters)) {
            return false;
        }
        static_cast<void>(sampleCpuEnvelopeChannel(chartEastMeters, chartSouthMeters, 1, elevationDeltaMeters));
        sampleOut.status = (hotSlot.hasSubaerialEvolution && hotSlot.hasGpuReadback)
                               ? engine::surfaceInspection::MesoTileInspectionStatus::LiveBaked
                               : engine::surfaceInspection::MesoTileInspectionStatus::SeedOnly;
        sampleOut.evolvedElevationMeters = evolvedElevationMeters;
        sampleOut.elevationDeltaMeters = elevationDeltaMeters;
        sampleOut.seedElevationMeters = evolvedElevationMeters - elevationDeltaMeters;
        if (hotSlot.hasCompiledRecipe) {
            const LiveMesoCachedTileSlotCold& coldSlot = coldSlots_[slotIndex];
            if (coldSlot.hasOperatorWeightMaps && coldSlot.compiledRecipe.usePerCellOperatorWeightMaps) {
                const glm::dvec2 tileCenter = computePlanetaryMesoTileCenterChartMeters(hotSlot.tileKey.tileEastIndex,
                                                                                        hotSlot.tileKey.tileSouthIndex);
                const PlanetaryOperatorWeightsSample localWeights = sampleBilinearOperatorWeightsFromTileMaps(
                    coldSlot.operatorWeightsARgba8, coldSlot.operatorWeightsBRgba8, coldSlot.operatorWeightsCRgba8,
                    chartEastMeters - tileCenter.x, chartSouthMeters - tileCenter.y);
                sampleOut.activeOperators = summarizeActiveMesoOperatorsAtPoint(coldSlot.compiledRecipe, localWeights);
                const MatchedCatalogMesoRecipe matched = matchNearestCatalogMesoRecipeAtPoint(
                    coldSlot.compiledRecipe, localWeights, hotSlot.hasSubaerialEvolution);
                sampleOut.recipeLabel = matched.recipeLabel;
                sampleOut.nearestCatalogRecipeName = matched.nearestCatalogRecipeName;
                sampleOut.catalogSpecimenIdentifier = matched.catalogSpecimenIdentifier;
                sampleOut.nearestCatalogRecipeSimilarity = matched.similarity;
            } else {
                sampleOut.activeOperators = summarizeActiveMesoOperators(coldSlot.compiledRecipe);
                const MatchedCatalogMesoRecipe matched =
                    matchNearestCatalogMesoRecipe(coldSlot.compiledRecipe, hotSlot.hasSubaerialEvolution);
                sampleOut.recipeLabel = matched.recipeLabel;
                sampleOut.nearestCatalogRecipeName = matched.nearestCatalogRecipeName;
                sampleOut.catalogSpecimenIdentifier = matched.catalogSpecimenIdentifier;
                sampleOut.nearestCatalogRecipeSimilarity = matched.similarity;
            }
        }
        return true;
    }
    return false;
}

engine::surfaceInspection::LiveMesoInspectionSampler LiveMesoSurfaceTilePool::makeInspectionSampler() const noexcept {
    if (!active_ || !planetaryResourcesAllocated_) {
        return {};
    }
    return engine::surfaceInspection::LiveMesoInspectionSampler{
        .context = this,
        .sampleElevationDeltaMeters = [](const void* context, double chartEastMeters, double chartSouthMeters,
                                         double& elevationDeltaMetersOut) noexcept -> bool {
            return static_cast<const LiveMesoSurfaceTilePool*>(context)->sampleGroundElevationDeltaMeters(
                chartEastMeters, chartSouthMeters, elevationDeltaMetersOut);
        },
        .sampleElevationDeltaAtDirectionMeters = [](const void* context, glm::dvec3 unitDirection,
                                                    double& elevationDeltaMetersOut) noexcept -> bool {
            return static_cast<const LiveMesoSurfaceTilePool*>(context)->sampleGroundElevationDeltaAtDirectionMeters(
                unitDirection, elevationDeltaMetersOut);
        },
        .inspectPoint = [](const void* context, double chartEastMeters, double chartSouthMeters,
                           engine::surfaceInspection::LiveMesoInspectionSample& sampleOut) -> bool {
            return static_cast<const LiveMesoSurfaceTilePool*>(context)->inspectPoint(chartEastMeters, chartSouthMeters,
                                                                                      sampleOut);
        },
    };
}

} // namespace derivean::terrain::meso_evolution
