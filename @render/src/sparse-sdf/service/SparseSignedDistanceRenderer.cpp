// Cohesive GPU Sparse 3D SDF renderer service (453 lines): coordinates toroidal ColumnContextClipmap updates via
// coalesced UnifiedMemoryUploadRing batches, identical-state upload elision, 4-ring brick atlas baking, raymarch
// visibility dispatch, and 288 KiB collision bubble readback lifecycle.
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "predictive-streaming/fn/ResolveSurfaceExplorerStreamingMotion.hpp"
#include "sparse-sdf/fn/BuildSparseSdfGridUniforms.hpp"
#include "sparse-sdf/fn/CoalesceDirtyClipmapSpans.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "sparse-sdf/fn/RecordSparseSdfVisibilityPasses.hpp"
#include "sparse-sdf/fn/SparseSdfBrickPoolOperations.hpp"
#include "sparse-sdf/fn/SparseSdfGpuTransfer.hpp"
#include "sparse-sdf/fn/UpdateColumnContextClipmap.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "unified-memory/fn/UnifiedMemoryAlignmentHelpers.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::render::sparseSdf {
namespace {

[[nodiscard]] bool uploadSparseSdfFramePayloadViaRing(
    unifiedMemory::UnifiedMemoryUploadRing& uploadRing, SDL_GPUCommandBuffer* commandBuffer,
    const detail::SparseSdfGpuResourceBundle& gpuResources,
    std::span<const terrain::sparseSdf::GpuColumnContextCell> cpuCells,
    std::span<const terrain::sparseSdf::DirtyClipmapBufferSpan> dirtySpans, bool tablesChanged,
    std::span<const terrain::sparseSdf::GpuGeologicalStackRecipe> recipes,
    std::span<const terrain::sparseSdf::GpuColumnStratigraphyRecord> stratigraphyRecords, bool uploadGridUniforms,
    const terrain::sparseSdf::SparseSdfGridUniforms& activeGridUniforms, std::size_t& uploadedBytesOut) noexcept {
    constexpr std::uint32_t cellByteStride =
        static_cast<std::uint32_t>(sizeof(terrain::sparseSdf::GpuColumnContextCell));
    constexpr std::uint32_t chunkBudgetBytes = 6U * 1024U * 1024U;
    constexpr std::uint32_t maximumCellsPerBatch = chunkBudgetBytes / cellByteStride;

    std::size_t spanCursor = 0U;
    std::uint32_t cellOffsetInSpan = 0U;
    bool pendingTablesAndUniforms = tablesChanged || uploadGridUniforms;
    while (spanCursor < dirtySpans.size() || pendingTablesAndUniforms) {
        unifiedMemory::UnifiedMemoryUploadBatch batch = uploadRing.beginBatch();
        if (!batch.isActive()) {
            return false;
        }
        std::uint32_t chunkCellsUsed = 0U;
        while (spanCursor < dirtySpans.size() && chunkCellsUsed < maximumCellsPerBatch) {
            const terrain::sparseSdf::DirtyClipmapBufferSpan& span = dirtySpans[spanCursor];
            const std::uint32_t remainingInSpan = span.cellCount - cellOffsetInSpan;
            const std::uint32_t copyCells = std::min(remainingInSpan, maximumCellsPerBatch - chunkCellsUsed);
            if (copyCells > 0U) {
                const std::uint32_t copyBytes = copyCells * cellByteStride;
                const std::uint32_t destinationOffsetBytes = (span.firstCellIndex + cellOffsetInSpan) * cellByteStride;
                if (!batch.queueBufferUploadCopy(gpuResources.columnContextClipmapBuffer, destinationOffsetBytes,
                                                 cpuCells.data() + span.firstCellIndex + cellOffsetInSpan, copyBytes,
                                                 false)) {
                    return false;
                }
                chunkCellsUsed += copyCells;
                cellOffsetInSpan += copyCells;
                uploadedBytesOut += static_cast<std::size_t>(copyBytes);
            }
            if (cellOffsetInSpan >= span.cellCount) {
                ++spanCursor;
                cellOffsetInSpan = 0U;
            }
        }
        if (spanCursor >= dirtySpans.size() && pendingTablesAndUniforms) {
            if (tablesChanged) {
                const auto recipesBytes =
                    static_cast<std::uint32_t>(recipes.size() * sizeof(terrain::sparseSdf::GpuGeologicalStackRecipe));
                const auto stratigraphyBytes = static_cast<std::uint32_t>(
                    stratigraphyRecords.size() * sizeof(terrain::sparseSdf::GpuColumnStratigraphyRecord));
                if (!batch.queueBufferUploadCopy(gpuResources.stackRecipesBuffer, 0U, recipes.data(), recipesBytes,
                                                 true) ||
                    !batch.queueBufferUploadCopy(gpuResources.stratigraphyRecordsBuffer, 0U, stratigraphyRecords.data(),
                                                 stratigraphyBytes, true)) {
                    return false;
                }
                uploadedBytesOut +=
                    static_cast<std::size_t>(recipesBytes) + static_cast<std::size_t>(stratigraphyBytes);
            }
            if (uploadGridUniforms) {
                if (!batch.queueBufferUploadCopy(gpuResources.gridStateStorageBuffer, 0U, &activeGridUniforms,
                                                 static_cast<std::uint32_t>(sizeof(activeGridUniforms)), true)) {
                    return false;
                }
            }
            pendingTablesAndUniforms = false;
        }
        if (!batch.flush(commandBuffer)) {
            return false;
        }
    }
    return true;
}

} // namespace

using namespace terrain::sparseSdf;

SparseSignedDistanceRenderer::~SparseSignedDistanceRenderer() {
    release();
}

bool SparseSignedDistanceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return supported_;
    }
    device_ = graphicsDevice.deviceHandle();
    uploadRing_ = &graphicsDevice.unifiedMemoryUploadRing();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || uploadRing_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }
    if (!detail::initializeSparseSdfGpuResources(graphicsDevice, gpuResources_) ||
        !collisionBubbleController_.initialize(device_, gpuResources_.evaluateCollisionBubblePipeline)) {
        release();
        return false;
    }
    resetColumnContextClipmap(clipmapState_);
    resetSparseSdfBrickPool(brickPoolState_);
    supported_ = true;
    return true;
}

void SparseSignedDistanceRenderer::release() noexcept {
    collisionBubbleController_.release();
    detail::releaseSparseSdfGpuResources(device_, gpuResources_);
    device_ = nullptr;
    uploadRing_ = nullptr;
    linearClampSampler_ = nullptr;
    supported_ = activeForCurrentFrame_ = hasValidClipmapForCurrentFrame_ = frameIdentityChangedThisFrame_ =
        hasPendingGpuSubmission_ = hasCommittedGridUniforms_ = hasPendingGridUniformUpload_ = false;
    activeFrameIdentity_ = {};
    committedGridUniforms_ = {};
    stagedGridUniforms_ = {};
    clipmapState_ = {};
    brickPoolState_ = {};
    frameCounter_ = brickPoolGeneration_ = lastUploadedBytes_ = lastBakedBrickCount_ = 0U;
    scratchBakeJobs_.clear();
    lastBakeEncodeMilliseconds_ = lastRaymarchEncodeMilliseconds_ = 0.0;
}

bool SparseSignedDistanceRenderer::prepareAndBakeFrame(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief* relief, double planetRadiusMeters,
    const world::PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue, bool allowProgressiveStreaming,
    std::uint64_t landingGeneration, terrain::meso_evolution::LiveMesoSurfaceTilePool* liveMesoSurfaceTilePool) {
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
            collisionBubbleController_.invalidate(samePlanetChartReanchor);
        }
    }
    frameIdentityChangedThisFrame_ = identityChanged;

    bool tablesChanged = false;
    updateColumnContextClipmapForObserver(clipmapState_, explorer, *relief, planetRadiusMeters, workQueue,
                                          identityChanged, scratchDirtySpans_, tablesChanged, localFlowPatchChanged,
                                          allowProgressiveStreaming, samePlanetChartReanchor, previousChartBasis);

    terrain::meso_evolution::LiveMesoTilePoolFrameResult mesoPoolResult{};
    if (liveMesoSurfaceTilePool != nullptr) {
        if (identityChanged) {
            liveMesoSurfaceTilePool->invalidateAllTiles();
        }
        // Keep active Live Meso quadrants populated immediately across chart reanchors so the terrain never flashes
        // to zero Meso delta for 1-4 frames while flying at high speed.
        const bool deferMesoBakeThisFrame = false;
        mesoPoolResult =
            liveMesoSurfaceTilePool->updateAndBakeFrame(commandBuffer, explorer, *relief, planetRadiusMeters,
                                                        allowProgressiveStreaming, workQueue, deferMesoBakeThisFrame);
    }

    const glm::vec3 observerChartMeters =
        terrain::sparseSdf::detail::reconstructObserverChartMeters(surfaceUniforms.eyeMetersAndRadius);

    // Coalesce fragmented toroidal column scrolls into bounded per-ring spans before populating the idempotent
    // 14.3 KiB Meso dirty-cell bitmask so GPU ApplyMesoSurfaceToClipmap re-composites every uploaded cell exactly once.
    scratchMesoDirtyBitmask_.fill(0U);
    if (liveMesoSurfaceTilePool != nullptr && mesoPoolResult.active && mesoPoolResult.poolChangedThisFrame) {
        const std::uint32_t ringLimit =
            std::min(terrain::meso_evolution::liveMesoClipmapAffectedRingCount, clipmapState_.maximumValidRingCount);
        std::uint32_t affectedRingMask = 0U;
        for (std::uint32_t ringIndex = 0U; ringIndex < ringLimit; ++ringIndex) {
            if ((clipmapState_.pendingFullRebuildRingMask & (1U << ringIndex)) != 0U) {
                continue;
            }
            const std::uint32_t firstCell = ringIndex * sparseSdfClipmapCellsPerRing;
            scratchDirtySpans_.push_back(DirtyClipmapBufferSpan{firstCell, sparseSdfClipmapCellsPerRing});
            affectedRingMask |= (1U << ringIndex);
        }
        clipmapState_.lastMutatedSolidRingMask |= affectedRingMask;
        clipmapState_.lastDirtyRingMask |= affectedRingMask;
        clipmapState_.lastDirtyFluidRingMask |= affectedRingMask;
    }
    detail::coalesceDirtyClipmapSpansPerRing(scratchDirtySpans_);
    if (liveMesoSurfaceTilePool != nullptr && mesoPoolResult.active) {
        constexpr std::uint32_t affectedCellLimit =
            terrain::meso_evolution::liveMesoClipmapAffectedRingCount * sparseSdfClipmapCellsPerRing;
        for (const DirtyClipmapBufferSpan& span : scratchDirtySpans_) {
            if (span.firstCellIndex >= affectedCellLimit) {
                continue;
            }
            const std::uint32_t spanEnd = std::min(span.firstCellIndex + span.cellCount, affectedCellLimit);
            detail::markMesoDirtyBitmaskRange(scratchMesoDirtyBitmask_, span.firstCellIndex, spanEnd);
        }
        if (mesoPoolResult.localObserverTileBakedThisFrame || mesoPoolResult.localObserverReadbackHarvestedThisFrame) {
            collisionBubbleController_.invalidate(true);
        }
    }

    const bool planetaryTerrainEligible = engine::surfaceExplorer::isPlanetarySurfaceTerrainEligible(relief);
    // Legacy Band A 3D Sparse SDF visual raymarching/cutout gutted for clean-slate unified adaptive GPU terrain (#816).
    constexpr bool bandAEligible = false;
    const bool forceBrickReset = identityChanged;
    scratchIndirectionUpdates_.clear();
    scratchBakeJobs_.clear();
    if (forceBrickReset) {
        // Evict with 3-frame slot quarantine so in-flight GPU atlas slots are never overwritten on chart reanchor.
        if (brickPoolState_.initialized) {
            evictAllSparseSdfRingSlots(brickPoolState_, frameCounter_);
        } else {
            resetSparseSdfBrickPool(brickPoolState_);
        }
        ++brickPoolGeneration_;
    }

    constexpr bool bandAActive = false;
    activeGridUniforms_ = terrain::sparseSdf::detail::buildSparseSdfGridUniforms(
        explorer, *relief, planetRadiusMeters, surfaceUniforms.solarIrradianceAndLightingOptions.y,
        surfaceUniforms.solarIrradianceAndLightingOptions.z, observerChartMeters, clipmapState_, brickPoolState_,
        bandAActive);

    const bool gridUniformsIdentical = hasCommittedGridUniforms_ && unifiedMemory::areGpuUniformWordsBitwiseIdentical(
                                                                        activeGridUniforms_, committedGridUniforms_);
    const bool elideGridUniformUpload =
        uploadRing_ != nullptr && uploadRing_->isUnifiedFastPathActive() && gridUniformsIdentical;
    if (elideGridUniformUpload) {
        uploadRing_->recordElidedIdenticalBufferUpload(static_cast<std::uint32_t>(sizeof(activeGridUniforms_)));
        hasPendingGridUniformUpload_ = false;
    } else {
        stagedGridUniforms_ = activeGridUniforms_;
        hasPendingGridUniformUpload_ = true;
    }
    if (uploadRing_ == nullptr ||
        !uploadSparseSdfFramePayloadViaRing(*uploadRing_, commandBuffer, gpuResources_, clipmapState_.cpuCells,
                                            scratchDirtySpans_, tablesChanged, clipmapState_.gpuRecipes,
                                            clipmapState_.gpuStratigraphyRecords, !elideGridUniformUpload,
                                            activeGridUniforms_, lastUploadedBytes_)) {
        return false;
    }
    // Composite live 2x2 Meso surface into ColumnContextClipmap BEFORE Band A SDF baking, collision bubble evaluation,
    // SurfaceLightingClipmap, GPU terrain meshlets, and GPU fluid so all 5 subsystems share ONE exact Meso truth!
    if (liveMesoSurfaceTilePool != nullptr && mesoPoolResult.active) {
        if (!liveMesoSurfaceTilePool->recordApplyToClipmap(commandBuffer, activeGridUniforms_,
                                                           gpuResources_.columnContextClipmapBuffer,
                                                           scratchMesoDirtyBitmask_)) {
            return false;
        }
    }

    hasValidClipmapForCurrentFrame_ = true;
    if (bandAEligible) {
        if (!detail::ensureSparseSdfBandABrickResources(device_, gpuResources_) ||
            !terrain::sparseSdf::detail::recordIndirectionUpdateDispatches(
                device_, commandBuffer, gpuResources_.updateIndirectionPipeline,
                gpuResources_.indirectionClipmapTexture, gpuResources_.indirectionUpdatesBuffer,
                gpuResources_.indirectionTransferBuffer, scratchIndirectionUpdates_) ||
            !terrain::sparseSdf::detail::recordBrickBakeDispatches(
                device_, commandBuffer, gpuResources_.bakeBricksPipeline, gpuResources_.brickAtlasTexture,
                gpuResources_.bakeJobsBuffer, gpuResources_.bakeJobsTransferBuffer,
                gpuResources_.columnContextClipmapBuffer, gpuResources_.stackRecipesBuffer,
                gpuResources_.stratigraphyRecordsBuffer, activeGridUniforms_, scratchBakeJobs_)) {
            return false;
        }
        lastBakedBrickCount_ = static_cast<std::uint32_t>(scratchBakeJobs_.size());
        activeForCurrentFrame_ = bandAActive;
    }
    const bool shouldMaintainCollisionBubble =
        planetaryTerrainEligible && (clipmapState_.pendingFullRebuildRingMask & 3U) == 0U &&
        (!explorer.flying || bandAEligible ||
         explorer.altitudeMeters <= sparseSdfCollisionBubbleFlightWarmupAltitudeMeters);
    if (shouldMaintainCollisionBubble) {
        const auto latestField = collisionBubbleController_.latestCollisionField();
        terrain::sparseSdf::detail::CollisionBubbleRefreshRequest bubbleRequest =
            terrain::sparseSdf::detail::planCollisionBubbleRefreshRequest(
                explorer, relief, observerChartMeters, planetRadiusMeters, nextIdentity.sourceMatterRevision,
                nextIdentity.liveOverlayRevision, allowProgressiveStreaming,
                identityChanged || mesoPoolResult.localObserverTileBakedThisFrame ||
                    mesoPoolResult.localObserverReadbackHarvestedThisFrame,
                latestField.get());
        if (liveMesoSurfaceTilePool != nullptr && mesoPoolResult.active) {
            const bool reliefProvidedLiveMesoChannel =
                relief != nullptr && relief->liveMesoElevation != nullptr &&
                relief->liveMesoElevation->acquireSampler().directionElevationAvailable();
            const bool observerAlreadyIncludesMesoElevation =
                engine::surfaceExplorer::hasActiveAbsoluteFlightElevation(explorer) ||
                (reliefProvidedLiveMesoChannel && !mesoPoolResult.localObserverReadbackHarvestedThisFrame &&
                 !identityChanged);
            double mesoDeltaMeters = 0.0;
            if (!observerAlreadyIncludesMesoElevation &&
                liveMesoSurfaceTilePool->sampleGroundElevationDeltaMeters(explorer.chartMeters.x,
                                                                          explorer.chartMeters.y, mesoDeltaMeters) &&
                std::isfinite(mesoDeltaMeters)) {
                // Bias the 31.5 m vertical collision bubble toward meso-sculpted ground only when observerChartMeters
                // did not already include LiveMesoElevationChannel, while keeping feet (+2.5 m) and head (+2.0 m)
                // inside the bubble so high-relief peaks never deadlock WALK.
                static_assert(engine::surfaceExplorer::surfacePlayerClearanceMeters + 4.5 <
                              engine::surfaceExplorer::localCollisionFieldExtentElevationMeters);
                const float playerFeetElevationMeters =
                    observerChartMeters.y - static_cast<float>(engine::surfaceExplorer::eyeHeightMeters);
                const float halfBubbleHeightMeters =
                    0.5f * static_cast<float>(engine::surfaceExplorer::localCollisionFieldExtentElevationMeters);
                const float minimumSafeCenterMeters =
                    playerFeetElevationMeters +
                    static_cast<float>(engine::surfaceExplorer::surfacePlayerClearanceMeters) + 2.0f -
                    halfBubbleHeightMeters;
                const float maximumSafeCenterMeters = playerFeetElevationMeters - 2.5f + halfBubbleHeightMeters;
                bubbleRequest.centerChartMeters.y =
                    std::clamp(bubbleRequest.centerChartMeters.y + static_cast<float>(mesoDeltaMeters),
                               minimumSafeCenterMeters, maximumSafeCenterMeters);
            }
        }
        const engine::predictiveStreaming::PredictiveStreamingMotion bubbleStreamingMotion =
            engine::predictiveStreaming::resolveSurfaceExplorerStreamingMotion(explorer);
        collisionBubbleController_.requestRefreshIfNeeded(
            bubbleRequest.centerChartMeters, explorer.up, explorer.east, planetRadiusMeters,
            nextIdentity.sourceMatterRevision, bubbleRequest.collisionOverlayRevision,
            bubbleRequest.forceAsynchronousRefresh, bubbleStreamingMotion);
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
    if (!activeForCurrentFrame_) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!detail::recordSparseSdfVisibilityPasses(device_, commandBuffer, gpuResources_, linearClampSampler_,
                                                 visibilityResources, cameraFrameUniforms, surfaceUniforms,
                                                 activeGridUniforms_)) {
        return false;
    }
    lastRaymarchEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool SparseSignedDistanceRenderer::recordConeLightingPass(
    SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    if (!activeForCurrentFrame_) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!detail::recordSparseSdfConeLightingPass(commandBuffer, gpuResources_, linearClampSampler_, visibilityResources,
                                                 cameraFrameUniforms, surfaceUniforms, activeGridUniforms_)) {
        return false;
    }
    lastRaymarchEncodeMilliseconds_ +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

void SparseSignedDistanceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (hasPendingGridUniformUpload_) {
            committedGridUniforms_ = stagedGridUniforms_;
            hasCommittedGridUniforms_ = true;
        }
        collisionBubbleController_.pollCompletedReadbacks();
    }
    if (wasSubmitted && hasValidClipmapForCurrentFrame_) {
        collisionBubbleController_.dispatchQueuedReadbackAfterSubmit(
            activeGridUniforms_, gpuResources_.columnContextClipmapBuffer, gpuResources_.stackRecipesBuffer,
            gpuResources_.stratigraphyRecordsBuffer);
    } else if (!wasSubmitted) {
        if (hasPendingGridUniformUpload_) {
            hasCommittedGridUniforms_ = false;
        }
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
    hasPendingGridUniformUpload_ = false;
    hasPendingGpuSubmission_ = false;
}

} // namespace derivean::render::sparseSdf
