// Cohesive RAII GPU service (576 lines): owns persistent 9x9x9 R16_FLOAT Sparse SDF Brick Pool (cycle=false),
// 4-ring R32_UINT indirection clipmaps (cycle=false), unified 7-ring toroidal 2D ColumnContextClipmap (0.5 m .. 1,048
// km shared across Band A SDF, Band B/C GPU Meshlets, GPU Fluid, and GPU SurfaceLightingClipmap bake), compute
// raymarching into Unified Visibility Buffer Channel 6, and async 144 KB Jolt collision bubble readback.
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "sparse-sdf/fn/SparseSdfBrickPoolOperations.hpp"
#include "sparse-sdf/fn/SparseSdfGpuTransfer.hpp"
#include "sparse-sdf/fn/UpdateColumnContextClipmap.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::render::sparseSdf {
namespace {

void releaseBuffer(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

void releaseTransfer(SDL_GPUDevice* device, SDL_GPUTransferBuffer*& transfer) noexcept {
    if (device != nullptr && transfer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transfer);
    }
    transfer = nullptr;
}

void releaseTexture(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

} // namespace

SparseSignedDistanceRenderer::~SparseSignedDistanceRenderer() {
    release();
}

bool SparseSignedDistanceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return supported_;
    }
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }

    constexpr SDL_GPUTextureUsageFlags atlasUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags indirectionUsage = SDL_GPU_TEXTUREUSAGE_GRAPHICS_STORAGE_READ |
                                                          SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ |
                                                          SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    if (!SDL_GPUTextureSupportsFormat(device_, SDL_GPU_TEXTUREFORMAT_R16_FLOAT, SDL_GPU_TEXTURETYPE_3D, atlasUsage) ||
        !SDL_GPUTextureSupportsFormat(device_, SDL_GPU_TEXTUREFORMAT_R32_UINT, SDL_GPU_TEXTURETYPE_3D,
                                      indirectionUsage)) {
        std::fprintf(stderr, "[sparse-sdf] GPU device lacks 3D R16_FLOAT or R32_UINT storage texture support.\n");
        release();
        return false;
    }

    const SDL_GPUTextureCreateInfo atlasTextureDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R16_FLOAT,
        .usage = atlasUsage,
        .width = sparseSdfAtlasWidthTexels,
        .height = sparseSdfAtlasHeightTexels,
        .layer_count_or_depth = sparseSdfAtlasDepthTexels,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    const SDL_GPUTextureCreateInfo indirectionTextureDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R32_UINT,
        .usage = indirectionUsage,
        .width = sparseSdfIndirectionTextureWidth,
        .height = sparseSdfIndirectionTextureHeight,
        .layer_count_or_depth = sparseSdfIndirectionTextureDepth,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    brickAtlasTexture_ = SDL_CreateGPUTexture(device_, &atlasTextureDescription);
    indirectionClipmapTexture_ = SDL_CreateGPUTexture(device_, &indirectionTextureDescription);

    constexpr std::uint32_t clipmapBytes =
        sparseSdfClipmapTotalCellCount * static_cast<std::uint32_t>(sizeof(GpuColumnContextCell));
    constexpr std::uint32_t recipesBytes =
        sparseSdfMaximumStackRecipes * static_cast<std::uint32_t>(sizeof(GpuGeologicalStackRecipe));
    constexpr std::uint32_t stratigraphyBytes =
        sparseSdfMaximumStratigraphyRecords * static_cast<std::uint32_t>(sizeof(GpuColumnStratigraphyRecord));
    constexpr std::uint32_t deltasBytes =
        sparseSdfMaximumLiveModificationDeltas * static_cast<std::uint32_t>(sizeof(GpuLiveModificationDelta));
    constexpr std::uint32_t gridStateBytes = static_cast<std::uint32_t>(sizeof(SparseSdfGridUniforms));
    constexpr std::uint32_t indirectionUpdatesBytes =
        sparseSdfMaximumIndirectionUpdatesPerDispatch * static_cast<std::uint32_t>(sizeof(SparseSdfIndirectionUpdate));
    constexpr std::uint32_t bakeJobsBytes =
        sparseSdfMaximumBakeJobsPerDispatch * static_cast<std::uint32_t>(sizeof(SparseSdfBrickBakeJob));
    constexpr std::uint32_t tablesTransferBytes =
        std::max({recipesBytes, stratigraphyBytes, deltasBytes, gridStateBytes});

    const auto makeBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t bytes) noexcept {
        const SDL_GPUBufferCreateInfo bufferCreateInfo{usage, bytes, 0U};
        return SDL_CreateGPUBuffer(device_, &bufferCreateInfo);
    };
    const auto makeUpload = [&](std::uint32_t bytes) noexcept {
        const SDL_GPUTransferBufferCreateInfo transferBufferCreateInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, bytes, 0U};
        return SDL_CreateGPUTransferBuffer(device_, &transferBufferCreateInfo);
    };
    columnContextClipmapBuffer_ = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, clipmapBytes);
    stackRecipesBuffer_ = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, recipesBytes);
    stratigraphyRecordsBuffer_ = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, stratigraphyBytes);
    liveModificationDeltasBuffer_ = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, deltasBytes);
    gridStateStorageBuffer_ = makeBuffer(SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, gridStateBytes);
    indirectionUpdatesBuffer_ = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, indirectionUpdatesBytes);
    bakeJobsBuffer_ = makeBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, bakeJobsBytes);

    clipmapTransferBuffer_ = makeUpload(sparseSdfClipmapTransferBufferBytes);
    tablesTransferBuffer_ = makeUpload(tablesTransferBytes);
    gridUniformTransferBuffer_ = makeUpload(sparseSdfGridUniformTransferBufferBytes);
    indirectionTransferBuffer_ = makeUpload(indirectionUpdatesBytes);
    bakeJobsTransferBuffer_ = makeUpload(bakeJobsBytes);

    updateIndirectionPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/UpdateSparseSdfIndirection.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    bakeBricksPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/BakeSparseSdfBricks.comp",
        .readOnlyStorageBufferCount = 5U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 9U,
        .threadCountY = 9U,
        .threadCountZ = 1U,
    });
    evaluateCollisionBubblePipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/EvaluateCollisionBubbleSdf.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    raymarchVisibilityPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/RaymarchSparseSdfVisibility.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    resolveVisibilityPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/sparse-sdf/ResolveSparseSdfVisibility.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });

    const bool allAllocated = brickAtlasTexture_ != nullptr && indirectionClipmapTexture_ != nullptr &&
                              columnContextClipmapBuffer_ != nullptr && stackRecipesBuffer_ != nullptr &&
                              stratigraphyRecordsBuffer_ != nullptr && liveModificationDeltasBuffer_ != nullptr &&
                              gridStateStorageBuffer_ != nullptr && indirectionUpdatesBuffer_ != nullptr &&
                              bakeJobsBuffer_ != nullptr && clipmapTransferBuffer_ != nullptr &&
                              tablesTransferBuffer_ != nullptr && gridUniformTransferBuffer_ != nullptr &&
                              indirectionTransferBuffer_ != nullptr && bakeJobsTransferBuffer_ != nullptr &&
                              updateIndirectionPipeline_ != nullptr && bakeBricksPipeline_ != nullptr &&
                              evaluateCollisionBubblePipeline_ != nullptr && raymarchVisibilityPipeline_ != nullptr &&
                              resolveVisibilityPipeline_ != nullptr &&
                              collisionBubbleController_.initialize(device_, evaluateCollisionBubblePipeline_);
    if (!allAllocated) {
        release();
        return false;
    }

    constexpr std::size_t atlasBytes = static_cast<std::size_t>(sparseSdfAtlasWidthTexels) *
                                       sparseSdfAtlasHeightTexels * sparseSdfAtlasDepthTexels * 2ULL;
    constexpr std::size_t indirectionBytes = static_cast<std::size_t>(sparseSdfIndirectionTextureWidth) *
                                             sparseSdfIndirectionTextureHeight * sparseSdfIndirectionTextureDepth *
                                             4ULL;
    allocatedGpuBytes_ = atlasBytes + indirectionBytes + clipmapBytes + recipesBytes + stratigraphyBytes + deltasBytes +
                         gridStateBytes + indirectionUpdatesBytes + bakeJobsBytes;
    resetColumnContextClipmap(clipmapState_);
    resetSparseSdfBrickPool(brickPoolState_);
    supported_ = true;
    return true;
}

void SparseSignedDistanceRenderer::release() noexcept {
    collisionBubbleController_.release();
    releaseTexture(device_, brickAtlasTexture_);
    releaseTexture(device_, indirectionClipmapTexture_);
    releaseBuffer(device_, columnContextClipmapBuffer_);
    releaseBuffer(device_, stackRecipesBuffer_);
    releaseBuffer(device_, stratigraphyRecordsBuffer_);
    releaseBuffer(device_, liveModificationDeltasBuffer_);
    releaseBuffer(device_, gridStateStorageBuffer_);
    releaseBuffer(device_, indirectionUpdatesBuffer_);
    releaseBuffer(device_, bakeJobsBuffer_);
    releaseTransfer(device_, clipmapTransferBuffer_);
    releaseTransfer(device_, tablesTransferBuffer_);
    releaseTransfer(device_, gridUniformTransferBuffer_);
    releaseTransfer(device_, indirectionTransferBuffer_);
    releaseTransfer(device_, bakeJobsTransferBuffer_);
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    updateIndirectionPipeline_ = bakeBricksPipeline_ = evaluateCollisionBubblePipeline_ = raymarchVisibilityPipeline_ =
        resolveVisibilityPipeline_ = nullptr;
    supported_ = activeForCurrentFrame_ = hasValidClipmapForCurrentFrame_ = frameIdentityChangedThisFrame_ =
        hasPendingGpuSubmission_ = false;
    activeFrameIdentity_ = {};
    clipmapState_ = {};
    brickPoolState_ = {};
    frameCounter_ = brickPoolGeneration_ = allocatedGpuBytes_ = lastUploadedBytes_ = lastBakedBrickCount_ = 0U;
    scratchBakeJobs_.clear();
    lastBakeEncodeMilliseconds_ = lastRaymarchEncodeMilliseconds_ = 0.0;
}

bool SparseSignedDistanceRenderer::prepareAndBakeFrame(SDL_GPUCommandBuffer* commandBuffer,
                                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       const engine::surfaceExplorer::SurfaceRelief* relief,
                                                       double planetRadiusMeters,
                                                       const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                       core::WorkQueue* workQueue, bool allowProgressiveStreaming,
                                                       std::uint64_t landingGeneration) {
    activeForCurrentFrame_ = false;
    hasValidClipmapForCurrentFrame_ = false;
    frameIdentityChangedThisFrame_ = false;
    lastUploadedBytes_ = 0U;
    lastBakedBrickCount_ = 0U;
    lastBakeEncodeMilliseconds_ = 0.0;
    if (!supported_ || commandBuffer == nullptr || relief == nullptr || !(planetRadiusMeters > 0.0)) {
        return true;
    }

    const auto started = std::chrono::steady_clock::now();
    ++frameCounter_;
    hasPendingGpuSubmission_ = true;
    collisionBubbleController_.pollCompletedReadbacks();

    const world::SurfaceFrameIdentity previousIdentity = activeFrameIdentity_;
    const world::SurfaceFrameIdentity nextIdentity =
        world::makeSurfaceFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);
    const bool identityChanged = !previousIdentity.initialized || !previousIdentity.matchesSolidSurface(nextIdentity);
    double chartShiftMeters = std::numeric_limits<double>::infinity();
    if (previousIdentity.initialized && identityChanged) {
        const double normalDot =
            std::clamp(glm::dot(previousIdentity.chartUpAxis, nextIdentity.chartUpAxis), -1.0, 1.0);
        chartShiftMeters = std::acos(normalDot) * std::max(nextIdentity.planetRadiusMeters, 1.0);
    }
    const bool samePlanetChartReanchor =
        previousIdentity.initialized && identityChanged && previousIdentity.planetSeed == nextIdentity.planetSeed &&
        previousIdentity.sourceRunIdentity == nextIdentity.sourceRunIdentity &&
        previousIdentity.sourceMatterRevision == nextIdentity.sourceMatterRevision &&
        previousIdentity.liveOverlayRevision == nextIdentity.liveOverlayRevision &&
        previousIdentity.landingGeneration == nextIdentity.landingGeneration &&
        std::abs(previousIdentity.planetRadiusMeters - nextIdentity.planetRadiusMeters) <= 1.0e-3 &&
        !previousIdentity.matchesChartFrame(nextIdentity) && chartShiftMeters <= world::maximumChartReanchorShiftMeters;
    const PreviousChartFrameBasis previousChartBasis{
        .eastAxis = previousIdentity.chartEastAxis,
        .upAxis = previousIdentity.chartUpAxis,
        .southAxis = previousIdentity.chartSouthAxis,
        .valid = previousIdentity.initialized,
    };
    const bool localFlowPatchChanged =
        !identityChanged && (previousIdentity.liveLocalFlowRevision != nextIdentity.liveLocalFlowRevision ||
                             previousIdentity.localFlowModeRevision != nextIdentity.localFlowModeRevision);
    if (identityChanged || localFlowPatchChanged) {
        activeFrameIdentity_ = nextIdentity;
        if (identityChanged) {
            collisionBubbleController_.invalidate();
        }
    }
    frameIdentityChangedThisFrame_ = identityChanged;

    // ALWAYS update the unified 7-ring toroidal ColumnContextClipmap (0.5 m .. 1,048 km) at EVERY altitude so Band
    // B/C GPU Meshlets, GPU Fluid, and GPU SurfaceLightingClipmap have authoritative planetary data even during orbital
    // descent; Band A Sparse SDF brick baking activates only within 270 m of the terrain!
    bool tablesChanged = false;
    bool liveDeltasChanged = false;
    updateColumnContextClipmapForObserver(clipmapState_, explorer, *relief, planetRadiusMeters, workQueue,
                                          identityChanged, scratchDirtySpans_, tablesChanged, liveDeltasChanged,
                                          localFlowPatchChanged, allowProgressiveStreaming, samePlanetChartReanchor,
                                          previousChartBasis);

    const float groundElevation = sampleColumnContextCenterSurfaceElevationMeters(
        clipmapState_, static_cast<float>(explorer.chartMeters.x), static_cast<float>(explorer.chartMeters.y));
    const double safeRadius = std::max(static_cast<double>(surfaceUniforms.eyeMetersAndRadius.w), 1.0);
    const double projectedX = static_cast<double>(surfaceUniforms.eyeMetersAndRadius.x);
    const double projectedY = static_cast<double>(surfaceUniforms.eyeMetersAndRadius.y);
    const double projectedZ = static_cast<double>(surfaceUniforms.eyeMetersAndRadius.z);
    const double radialDenominator = std::max(safeRadius + projectedY, 1.0);
    const double scaledX = projectedX / radialDenominator;
    const double scaledZ = projectedZ / radialDenominator;
    const double squaredOffset = scaledX * scaledX + scaledZ * scaledZ;
    const double lengthFactor = std::sqrt(1.0 + squaredOffset);
    const double radialDropFactor = squaredOffset / (lengthFactor * (1.0 + lengthFactor));
    const double eyeElevationMeters =
        (projectedY + safeRadius * radialDropFactor) / std::max(1.0 - radialDropFactor, 1.0e-4);
    const glm::vec3 observerChartMeters{
        static_cast<float>(scaledX * safeRadius),
        static_cast<float>(eyeElevationMeters),
        static_cast<float>(scaledZ * safeRadius),
    };

    const bool planetaryTerrainEligible = engine::surfaceExplorer::isPlanetarySurfaceTerrainEligible(relief);
    const bool bandAEligible = planetaryTerrainEligible &&
                               explorer.altitudeMeters <= sparseSdfBandAOuterRadiusMeters + 120.0 &&
                               (clipmapState_.pendingFullRebuildRingMask & 3U) == 0U;
    scratchIndirectionUpdates_.clear();
    scratchBakeJobs_.clear();
    if (bandAEligible) {
        planSparseSdfFrameBrickStreaming(brickPoolState_, observerChartMeters, groundElevation, clipmapState_,
                                         frameCounter_, identityChanged || liveDeltasChanged, allowProgressiveStreaming,
                                         scratchIndirectionUpdates_, scratchBakeJobs_);
        if (identityChanged || liveDeltasChanged || !scratchIndirectionUpdates_.empty() || !scratchBakeJobs_.empty()) {
            ++brickPoolGeneration_;
        }
    } else if (identityChanged) {
        resetSparseSdfBrickPool(brickPoolState_);
        ++brickPoolGeneration_;
    }

    // Build exact world-locked planet anchor (int3 whole meters + float3 fractional meters) for zero noise swimming.
    const glm::dvec3 anchorWorldMeters = explorer.up * planetRadiusMeters;
    const glm::dvec3 anchorWholeDouble = glm::floor(anchorWorldMeters);
    const glm::ivec3 anchorWhole{static_cast<std::int32_t>(anchorWholeDouble.x),
                                 static_cast<std::int32_t>(anchorWholeDouble.y),
                                 static_cast<std::int32_t>(anchorWholeDouble.z)};
    const glm::vec3 anchorFraction{static_cast<float>(anchorWorldMeters.x - anchorWholeDouble.x),
                                   static_cast<float>(anchorWorldMeters.y - anchorWholeDouble.y),
                                   static_cast<float>(anchorWorldMeters.z - anchorWholeDouble.z)};
    const std::uint64_t seed = relief->planetaryCells ? relief->planetaryCells->planetSeed : 0U;

    std::array<glm::vec4, sparseSdfClipmapRingCount> ringOriginsAndSpacing{};
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const ToroidalClipmapRingState& ring = clipmapState_.rings[ringIndex];
        const std::uint32_t wrapX = static_cast<std::uint32_t>(ring.originCellX) & (ring.gridSide - 1U);
        const std::uint32_t wrapZ = static_cast<std::uint32_t>(ring.originCellZ) & (ring.gridSide - 1U);
        const std::uint32_t packedWrap = (wrapX & 0xFFFFU) | ((wrapZ & 0xFFFFU) << 16U);
        const float originEastMeters = ring.hasPreservedOriginChartMeters
                                           ? ring.preservedOriginEastMeters
                                           : (static_cast<float>(ring.originCellX) * ring.cellSpacingMeters);
        const float originSouthMeters = ring.hasPreservedOriginChartMeters
                                            ? ring.preservedOriginSouthMeters
                                            : (static_cast<float>(ring.originCellZ) * ring.cellSpacingMeters);
        ringOriginsAndSpacing[ringIndex] = glm::vec4{
            originEastMeters,
            originSouthMeters,
            ring.cellSpacingMeters,
            std::bit_cast<float>(packedWrap),
        };
    }

    const bool bandAActive = bandAEligible && brickPoolState_.activeAllocatedSlotCount > 0U &&
                             brickPoolState_.minimumDistanceToActiveBrickMeters <= sparseSdfBandAOuterRadiusMeters;
    const std::uint32_t gridFlags = sparseSdfGridFlagClipmapValid | (bandAActive ? sparseSdfGridFlagBandAActive : 0U) |
                                    ((clipmapState_.minimumValidRingIndex & 0xFU) << 8U);
    const auto& ringOrigins = brickPoolState_.ringOrigins;
    activeGridUniforms_ = SparseSdfGridUniforms{
        .anchorWorldWholeMetersAndSeedLow = {anchorWhole.x, anchorWhole.y, anchorWhole.z,
                                             static_cast<std::int32_t>(seed & 0xFFFFFFFFULL)},
        .anchorWorldFractionAndSeedHigh = {anchorFraction.x, anchorFraction.y, anchorFraction.z,
                                           std::bit_cast<float>(static_cast<std::uint32_t>(seed >> 32U))},
        .chartEastWorldAndRadius = {static_cast<float>(explorer.east.x), static_cast<float>(explorer.east.y),
                                    static_cast<float>(explorer.east.z), static_cast<float>(planetRadiusMeters)},
        .chartUpWorldAndBandACutout = {static_cast<float>(explorer.up.x), static_cast<float>(explorer.up.y),
                                       static_cast<float>(explorer.up.z),
                                       bandAActive ? sparseSdfBandACutoutRadiusMeters : 0.0f},
        .chartSouthWorldAndBandAOuter = {static_cast<float>(explorer.south.x), static_cast<float>(explorer.south.y),
                                         static_cast<float>(explorer.south.z), sparseSdfBandAOuterRadiusMeters},
        .observerChartAndElapsedSeconds = {observerChartMeters.x, observerChartMeters.y, observerChartMeters.z,
                                           surfaceUniforms.solarIrradianceAndLightingOptions.y},
        .clipmapRingOriginsAndSpacing = ringOriginsAndSpacing,
        .clipmapDimensionsAndCounts = {sparseSdfClipmapRingSide, clipmapState_.maximumValidRingCount,
                                       static_cast<std::uint32_t>(clipmapState_.liveModificationDeltas.size()),
                                       gridFlags},
        .ringBrickOrigin0AndEdge = {ringOrigins[0U].x, ringOrigins[0U].y, ringOrigins[0U].z,
                                    std::bit_cast<std::int32_t>(sparseSdfRingConfigurations[0U].brickEdgeMeters)},
        .ringBrickOrigin1AndEdge = {ringOrigins[1U].x, ringOrigins[1U].y, ringOrigins[1U].z,
                                    std::bit_cast<std::int32_t>(sparseSdfRingConfigurations[1U].brickEdgeMeters)},
        .ringBrickOrigin2AndEdge = {ringOrigins[2U].x, ringOrigins[2U].y, ringOrigins[2U].z,
                                    std::bit_cast<std::int32_t>(sparseSdfRingConfigurations[2U].brickEdgeMeters)},
        .ringBrickOrigin3AndEdge = {ringOrigins[3U].x, ringOrigins[3U].y, ringOrigins[3U].z,
                                    std::bit_cast<std::int32_t>(sparseSdfRingConfigurations[3U].brickEdgeMeters)},
        .ringGridDimensions01 = {sparseSdfRingConfigurations[0U].gridDimensionHorizontal,
                                 sparseSdfRingConfigurations[0U].gridDimensionVertical,
                                 sparseSdfRingConfigurations[1U].gridDimensionHorizontal,
                                 sparseSdfRingConfigurations[1U].gridDimensionVertical},
        .ringGridDimensions23 = {sparseSdfRingConfigurations[2U].gridDimensionHorizontal,
                                 sparseSdfRingConfigurations[2U].gridDimensionVertical,
                                 sparseSdfRingConfigurations[3U].gridDimensionHorizontal,
                                 sparseSdfRingConfigurations[3U].gridDimensionVertical},
        .atlasGridDimensionsAndReserved = {sparseSdfAtlasBricksX, sparseSdfAtlasBricksY, sparseSdfAtlasBricksZ,
                                           sparseSdfIndirectionZSliceStride},
        .activeBrickVerticalBoundsAndReserved = {brickPoolState_.activeBricksMinimumElevationMeters - 24.0f,
                                                 brickPoolState_.activeBricksMaximumElevationMeters + 24.0f,
                                                 bandAActive ? 1.0f : 0.0f, 0.0f},
    };

    if (!detail::uploadDirtyColumnContextSpans(device_, commandBuffer, clipmapTransferBuffer_,
                                               sparseSdfClipmapTransferBufferBytes, columnContextClipmapBuffer_,
                                               clipmapState_.cpuCells, scratchDirtySpans_, lastUploadedBytes_)) {
        return false;
    }
    if (tablesChanged) {
        const auto& recipes = clipmapState_.gpuRecipes;
        const auto& stratigraphyRecords = clipmapState_.gpuStratigraphyRecords;
        const auto recipesBytes = static_cast<std::uint32_t>(recipes.size() * sizeof(GpuGeologicalStackRecipe));
        const auto stratigraphyBytes =
            static_cast<std::uint32_t>(stratigraphyRecords.size() * sizeof(GpuColumnStratigraphyRecord));
        if (!detail::uploadContiguousBufferViaTransfer(device_, commandBuffer, tablesTransferBuffer_,
                                                       stackRecipesBuffer_, 0U, recipes.data(), recipesBytes, true) ||
            !detail::uploadContiguousBufferViaTransfer(device_, commandBuffer, tablesTransferBuffer_,
                                                       stratigraphyRecordsBuffer_, 0U, stratigraphyRecords.data(),
                                                       stratigraphyBytes, true)) {
            return false;
        }
        lastUploadedBytes_ += recipesBytes + stratigraphyBytes;
    }
    if (liveDeltasChanged && !clipmapState_.liveModificationDeltas.empty()) {
        const auto& deltas = clipmapState_.liveModificationDeltas;
        const auto deltasBytes = static_cast<std::uint32_t>(deltas.size() * sizeof(GpuLiveModificationDelta));
        if (!detail::uploadContiguousBufferViaTransfer(device_, commandBuffer, tablesTransferBuffer_,
                                                       liveModificationDeltasBuffer_, 0U, deltas.data(), deltasBytes,
                                                       true)) {
            return false;
        }
        lastUploadedBytes_ += deltasBytes;
    }
    if (!detail::uploadContiguousBufferViaTransfer(device_, commandBuffer, gridUniformTransferBuffer_,
                                                   gridStateStorageBuffer_, 0U, &activeGridUniforms_,
                                                   static_cast<std::uint32_t>(sizeof(activeGridUniforms_)), true)) {
        return false;
    }

    hasValidClipmapForCurrentFrame_ = true;
    if (bandAEligible) {
        if (!detail::recordIndirectionUpdateDispatches(device_, commandBuffer, updateIndirectionPipeline_,
                                                       indirectionClipmapTexture_, indirectionUpdatesBuffer_,
                                                       indirectionTransferBuffer_, scratchIndirectionUpdates_) ||
            !detail::recordBrickBakeDispatches(device_, commandBuffer, bakeBricksPipeline_, brickAtlasTexture_,
                                               bakeJobsBuffer_, bakeJobsTransferBuffer_, columnContextClipmapBuffer_,
                                               stackRecipesBuffer_, stratigraphyRecordsBuffer_,
                                               liveModificationDeltasBuffer_, activeGridUniforms_, scratchBakeJobs_)) {
            return false;
        }
        lastBakedBrickCount_ = static_cast<std::uint32_t>(scratchBakeJobs_.size());
        activeForCurrentFrame_ = bandAActive;
        const bool requireImmediateCollisionSync = !explorer.flying && (!allowProgressiveStreaming || identityChanged);
        collisionBubbleController_.requestRefreshIfNeeded(observerChartMeters, explorer.up, explorer.east,
                                                          planetRadiusMeters, nextIdentity.liveOverlayRevision,
                                                          requireImmediateCollisionSync);
    }

    lastBakeEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool SparseSignedDistanceRenderer::recordRaymarchVisibilityPass(
    SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    lastRaymarchEncodeMilliseconds_ = 0.0;
    if (!activeForCurrentFrame_ || commandBuffer == nullptr || raymarchVisibilityPipeline_ == nullptr ||
        resolveVisibilityPipeline_ == nullptr || visibilityResources.visibilityPayloadTexture == nullptr ||
        visibilityResources.visibilityDepthBuffer == nullptr || visibilityResources.resolvedSurfaceBuffer == nullptr) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    const std::uint32_t groupCountX = (cameraFrameUniforms.viewportExtentAndReserved.x + 7U) / 8U;
    const std::uint32_t groupCountY = (cameraFrameUniforms.viewportExtentAndReserved.y + 7U) / 8U;

    // Pass 1: Decoupled low-register sphere-tracer writing Channel 6 payload + depth (cycle=false preserves Band B/C).
    const SDL_GPUStorageTextureReadWriteBinding payloadBinding{
        .texture = visibilityResources.visibilityPayloadTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
    };
    const SDL_GPUStorageBufferReadWriteBinding depthBinding{
        .buffer = visibilityResources.visibilityDepthBuffer,
        .cycle = false,
    };
    SDL_GPUComputePass* raymarchPass = SDL_BeginGPUComputePass(commandBuffer, &payloadBinding, 1U, &depthBinding, 1U);
    if (raymarchPass == nullptr) {
        return false;
    }
    const SDL_GPUTextureSamplerBinding atlasSamplerBinding{brickAtlasTexture_, linearClampSampler_};
    SDL_BindGPUComputePipeline(raymarchPass, raymarchVisibilityPipeline_);
    SDL_BindGPUComputeSamplers(raymarchPass, 0U, &atlasSamplerBinding, 1U);
    SDL_BindGPUComputeStorageTextures(raymarchPass, 0U, &indirectionClipmapTexture_, 1U);
    SDL_BindGPUComputeStorageBuffers(raymarchPass, 0U, &columnContextClipmapBuffer_, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &activeGridUniforms_, sizeof(activeGridUniforms_));
    SDL_DispatchGPUCompute(raymarchPass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(raymarchPass);

    // Pass 2: Channel 6 VolumeStack normal/curvature/optics resolve (cycle=true cycles resolvedSurfaceBuffer fresh).
    const SDL_GPUStorageBufferReadWriteBinding resolvedSurfaceBinding{
        .buffer = visibilityResources.resolvedSurfaceBuffer,
        .cycle = true,
    };
    SDL_GPUComputePass* resolvePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resolvedSurfaceBinding, 1U);
    if (resolvePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUBuffer*, 3U> resolveReadOnlyBuffers{columnContextClipmapBuffer_, stackRecipesBuffer_,
                                                                stratigraphyRecordsBuffer_};
    SDL_BindGPUComputePipeline(resolvePass, resolveVisibilityPipeline_);
    SDL_BindGPUComputeStorageTextures(resolvePass, 0U, &visibilityResources.visibilityPayloadTexture, 1U);
    SDL_BindGPUComputeStorageBuffers(resolvePass, 0U, resolveReadOnlyBuffers.data(), 3U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &activeGridUniforms_, sizeof(activeGridUniforms_));
    SDL_DispatchGPUCompute(resolvePass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(resolvePass);

    lastRaymarchEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void SparseSignedDistanceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && activeForCurrentFrame_) {
        collisionBubbleController_.dispatchQueuedReadbackAfterSubmit(activeGridUniforms_, columnContextClipmapBuffer_,
                                                                     stackRecipesBuffer_, stratigraphyRecordsBuffer_,
                                                                     liveModificationDeltasBuffer_);
    } else if (!wasSubmitted) {
        if (hasPendingGpuSubmission_) {
            activeFrameIdentity_ = {};
            clipmapState_.initialized = false;
            resetSparseSdfBrickPool(brickPoolState_);
            ++brickPoolGeneration_;
            collisionBubbleController_.invalidate();
        }
        activeForCurrentFrame_ = false;
        hasValidClipmapForCurrentFrame_ = false;
    }
    hasPendingGpuSubmission_ = false;
}

} // namespace derivean::render::sparseSdf
