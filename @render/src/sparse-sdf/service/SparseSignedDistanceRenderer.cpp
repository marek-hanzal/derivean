// Cohesive GPU Sparse 3D SDF renderer service (277 lines): coordinates toroidal ColumnContextClipmap updates,
// 4-ring brick atlas baking, raymarch visibility dispatch, and 288 KiB collision bubble readback lifecycle.
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "sparse-sdf/fn/BuildSparseSdfGridUniforms.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "sparse-sdf/fn/RecordSparseSdfVisibilityPasses.hpp"
#include "sparse-sdf/fn/SparseSdfBrickPoolOperations.hpp"
#include "sparse-sdf/fn/SparseSdfGpuTransfer.hpp"
#include "sparse-sdf/fn/UpdateColumnContextClipmap.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::render::sparseSdf {

using namespace terrain::sparseSdf;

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
    linearClampSampler_ = nullptr;
    supported_ = activeForCurrentFrame_ = hasValidClipmapForCurrentFrame_ = frameIdentityChangedThisFrame_ =
        hasPendingGpuSubmission_ = false;
    activeFrameIdentity_ = {};
    clipmapState_ = {};
    brickPoolState_ = {};
    frameCounter_ = brickPoolGeneration_ = lastUploadedBytes_ = lastBakedBrickCount_ = 0U;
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
            collisionBubbleController_.invalidate(samePlanetChartReanchor);
        }
    }
    frameIdentityChangedThisFrame_ = identityChanged;

    bool tablesChanged = false;
    updateColumnContextClipmapForObserver(clipmapState_, explorer, *relief, planetRadiusMeters, workQueue,
                                          identityChanged, scratchDirtySpans_, tablesChanged, localFlowPatchChanged,
                                          allowProgressiveStreaming, samePlanetChartReanchor, previousChartBasis);

    const float groundElevation = sampleColumnContextCenterSurfaceElevationMeters(
        clipmapState_, static_cast<float>(explorer.chartMeters.x), static_cast<float>(explorer.chartMeters.y));
    const glm::vec3 observerChartMeters =
        terrain::sparseSdf::detail::reconstructObserverChartMeters(surfaceUniforms.eyeMetersAndRadius);

    const bool planetaryTerrainEligible = engine::surfaceExplorer::isPlanetarySurfaceTerrainEligible(relief);
    const bool bandAEligible = planetaryTerrainEligible &&
                               explorer.altitudeMeters <= sparseSdfBandAOuterRadiusMeters + 120.0 &&
                               (clipmapState_.pendingFullRebuildRingMask & 3U) == 0U;
    scratchIndirectionUpdates_.clear();
    scratchBakeJobs_.clear();
    if (bandAEligible) {
        planSparseSdfFrameBrickStreaming(brickPoolState_, observerChartMeters, groundElevation, clipmapState_,
                                         frameCounter_, identityChanged, allowProgressiveStreaming,
                                         scratchIndirectionUpdates_, scratchBakeJobs_);
        if (identityChanged || !scratchIndirectionUpdates_.empty() || !scratchBakeJobs_.empty()) {
            ++brickPoolGeneration_;
        }
    } else if (identityChanged) {
        // Evict with 3-frame slot quarantine so in-flight GPU atlas slots are never overwritten on chart reanchor.
        if (brickPoolState_.initialized) {
            evictAllSparseSdfRingSlots(brickPoolState_, frameCounter_);
        } else {
            resetSparseSdfBrickPool(brickPoolState_);
        }
        ++brickPoolGeneration_;
    }

    const bool ringThreeReady = brickPoolState_.ringThreeWarmedUp || !brickPoolState_.hasPendingRingThreeBricks;
    const bool bandAActive = bandAEligible && ringThreeReady && brickPoolState_.activeAllocatedSlotCount > 0U &&
                             brickPoolState_.minimumDistanceToActiveBrickMeters <= sparseSdfBandAOuterRadiusMeters;
    activeGridUniforms_ = terrain::sparseSdf::detail::buildSparseSdfGridUniforms(
        explorer, *relief, planetRadiusMeters, surfaceUniforms.solarIrradianceAndLightingOptions.y,
        surfaceUniforms.solarIrradianceAndLightingOptions.z, observerChartMeters, clipmapState_, brickPoolState_,
        bandAActive, gpuResources_.sharpTileCapacityPerKind);

    if (!terrain::sparseSdf::detail::uploadDirtyColumnContextSpans(
            device_, commandBuffer, gpuResources_.clipmapTransferBuffer, sparseSdfClipmapTransferBufferBytes,
            gpuResources_.columnContextClipmapBuffer, clipmapState_.cpuCells, scratchDirtySpans_, lastUploadedBytes_)) {
        return false;
    }
    if (tablesChanged) {
        const auto& recipes = clipmapState_.gpuRecipes;
        const auto& stratigraphyRecords = clipmapState_.gpuStratigraphyRecords;
        const auto recipesBytes = static_cast<std::uint32_t>(recipes.size() * sizeof(GpuGeologicalStackRecipe));
        const auto stratigraphyBytes =
            static_cast<std::uint32_t>(stratigraphyRecords.size() * sizeof(GpuColumnStratigraphyRecord));
        if (!terrain::sparseSdf::detail::uploadContiguousBufferViaTransfer(
                device_, commandBuffer, gpuResources_.tablesTransferBuffer, gpuResources_.stackRecipesBuffer, 0U,
                recipes.data(), recipesBytes, true) ||
            !terrain::sparseSdf::detail::uploadContiguousBufferViaTransfer(
                device_, commandBuffer, gpuResources_.tablesTransferBuffer, gpuResources_.stratigraphyRecordsBuffer, 0U,
                stratigraphyRecords.data(), stratigraphyBytes, true)) {
            return false;
        }
        lastUploadedBytes_ += recipesBytes + stratigraphyBytes;
    }
    if (!terrain::sparseSdf::detail::uploadContiguousBufferViaTransfer(
            device_, commandBuffer, gpuResources_.gridUniformTransferBuffer, gpuResources_.gridStateStorageBuffer, 0U,
            &activeGridUniforms_, static_cast<std::uint32_t>(sizeof(activeGridUniforms_)), true)) {
        return false;
    }

    hasValidClipmapForCurrentFrame_ = true;
    if (bandAEligible) {
        if (!terrain::sparseSdf::detail::recordIndirectionUpdateDispatches(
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
        const terrain::sparseSdf::detail::CollisionBubbleRefreshRequest bubbleRequest =
            terrain::sparseSdf::detail::planCollisionBubbleRefreshRequest(
                explorer, relief, observerChartMeters, planetRadiusMeters, nextIdentity.sourceMatterRevision,
                nextIdentity.liveOverlayRevision, allowProgressiveStreaming, identityChanged, latestField.get());
        collisionBubbleController_.requestRefreshIfNeeded(bubbleRequest.centerChartMeters, explorer.up, explorer.east,
                                                          planetRadiusMeters, nextIdentity.sourceMatterRevision,
                                                          bubbleRequest.collisionOverlayRevision,
                                                          bubbleRequest.requireImmediateSync);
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
    activeGridUniforms_.clipmapDimensionsAndCounts.z = gpuResources_.sharpTileCapacityPerKind;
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
    if (wasSubmitted && hasValidClipmapForCurrentFrame_) {
        collisionBubbleController_.dispatchQueuedReadbackAfterSubmit(
            activeGridUniforms_, gpuResources_.columnContextClipmapBuffer, gpuResources_.stackRecipesBuffer,
            gpuResources_.stratigraphyRecordsBuffer);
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
