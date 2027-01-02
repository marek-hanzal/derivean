// Cohesive triple-buffered fence-free async GPU->CPU 288 KiB collision bubble service (368 lines): owns 3-slot
// hot/cold split SDL_GPU storage, download transfer, and fence handles, dispatches EvaluateCollisionBubbleSdf.comp
// with zero main-thread blocking waits, coalesces busy-ring requests, and discards pre-invalidation readbacks.
#include "sparse-sdf/service/CollisionBubbleReadbackController.hpp"

#include "predictive-streaming/fn/PredictStreamingFocus.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <glm/geometric.hpp>

namespace derivean::terrain::sparseSdf {
namespace {

using engine::surfaceExplorer::localCollisionFieldByteSize;
using engine::surfaceExplorer::localCollisionFieldSamplesX;
using engine::surfaceExplorer::localCollisionFieldSamplesY;
using engine::surfaceExplorer::localCollisionFieldSamplesZ;
using engine::surfaceExplorer::localCollisionFieldTotalSampleCount;
using engine::surfaceExplorer::localCollisionFieldVoxelSpacingMeters;
using engine::surfaceExplorer::LocalSignedDistanceCollisionField;

} // namespace

CollisionBubbleReadbackController::~CollisionBubbleReadbackController() {
    release();
}

bool CollisionBubbleReadbackController::initialize(SDL_GPUDevice* device,
                                                   SDL_GPUComputePipeline* evaluateBubblePipeline) noexcept {
    if (initialized_) {
        return true;
    }
    if (device == nullptr || evaluateBubblePipeline == nullptr) {
        return false;
    }
    device_ = device;
    evaluateBubblePipeline_ = evaluateBubblePipeline;
    constexpr auto bufferBytes = static_cast<std::uint32_t>(localCollisionFieldByteSize);
    for (CollisionBubbleReadbackSlotCold& coldSlot : coldSlots_) {
        const SDL_GPUBufferCreateInfo storageDescription{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
            .size = bufferBytes,
            .props = 0U,
        };
        const SDL_GPUTransferBufferCreateInfo downloadDescription{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
            .size = bufferBytes,
            .props = 0U,
        };
        coldSlot.gpuStorageBuffer = SDL_CreateGPUBuffer(device_, &storageDescription);
        coldSlot.downloadTransferBuffer = SDL_CreateGPUTransferBuffer(device_, &downloadDescription);
        if (coldSlot.gpuStorageBuffer == nullptr || coldSlot.downloadTransferBuffer == nullptr) {
            release();
            return false;
        }
    }
    telemetry_ = {};
    telemetry_.asyncReadbackRingSlotCapacity = static_cast<std::uint32_t>(slotCount);
    initialized_ = true;
    return true;
}

void CollisionBubbleReadbackController::release() noexcept {
    if (device_ != nullptr) {
        for (std::size_t slotIndex = 0U; slotIndex < slotCount; ++slotIndex) {
            CollisionBubbleReadbackSlotHot& hotSlot = hotSlots_[slotIndex];
            CollisionBubbleReadbackSlotCold& coldSlot = coldSlots_[slotIndex];
            if (hotSlot.pendingFence != nullptr) {
                SDL_WaitForGPUFences(device_, true, &hotSlot.pendingFence, 1U);
                SDL_ReleaseGPUFence(device_, hotSlot.pendingFence);
                hotSlot.pendingFence = nullptr;
            }
            if (coldSlot.downloadTransferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device_, coldSlot.downloadTransferBuffer);
                coldSlot.downloadTransferBuffer = nullptr;
            }
            if (coldSlot.gpuStorageBuffer != nullptr) {
                SDL_ReleaseGPUBuffer(device_, coldSlot.gpuStorageBuffer);
                coldSlot.gpuStorageBuffer = nullptr;
            }
            hotSlot.inFlight = false;
        }
    }
    device_ = nullptr;
    evaluateBubblePipeline_ = nullptr;
    latestField_.reset();
    telemetry_ = {};
    hasDispatchedAny_ = hasQueuedDispatch_ = initialized_ = false;
    nextSlotIndex_ = 0U;
    nextRevisionNumber_ = 1U;
    minimumValidRevision_ = 0U;
}

void CollisionBubbleReadbackController::invalidate(bool preserveLatestField) noexcept {
    minimumValidRevision_ = nextRevisionNumber_;
    if (!preserveLatestField) {
        latestField_.reset();
    }
    hasDispatchedAny_ = false;
    hasQueuedDispatch_ = false;
}

void CollisionBubbleReadbackController::refreshInFlightTelemetry() noexcept {
    std::uint32_t activeSlots = 0U;
    for (const CollisionBubbleReadbackSlotHot& hotSlot : hotSlots_) {
        if (hotSlot.inFlight) {
            ++activeSlots;
        }
    }
    telemetry_.asyncReadbackRingSlotsInFlight = activeSlots;
    telemetry_.peakAsyncReadbackRingSlotsInFlight =
        std::max(telemetry_.peakAsyncReadbackRingSlotsInFlight, activeSlots);
}

bool CollisionBubbleReadbackController::hasValidInFlightSlot() const noexcept {
    for (const CollisionBubbleReadbackSlotHot& hotSlot : hotSlots_) {
        if (hotSlot.inFlight && hotSlot.revision >= minimumValidRevision_) {
            return true;
        }
    }
    return false;
}

void CollisionBubbleReadbackController::harvestCompletedSlot(std::size_t slotIndex) noexcept {
    CollisionBubbleReadbackSlotHot& hotSlot = hotSlots_[slotIndex];
    const CollisionBubbleReadbackSlotCold& coldSlot = coldSlots_[slotIndex];
    if (!hotSlot.inFlight || hotSlot.pendingFence == nullptr) {
        return;
    }
    if (hotSlot.revision >= minimumValidRevision_) {
        const void* mapped = SDL_MapGPUTransferBuffer(device_, coldSlot.downloadTransferBuffer, false);
        if (mapped != nullptr) {
            try {
                auto field = std::make_shared<LocalSignedDistanceCollisionField>();
                field->originChartMeters = glm::dvec3{coldSlot.originChartMeters};
                field->chartUp = coldSlot.chartUp;
                field->chartEast = coldSlot.chartEast;
                field->planetRadiusMeters = coldSlot.planetRadiusMeters;
                field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
                field->samplesX = localCollisionFieldSamplesX;
                field->samplesY = localCollisionFieldSamplesY;
                field->samplesZ = localCollisionFieldSamplesZ;
                field->fieldRevision = hotSlot.revision;
                field->sourceMatterRevision = coldSlot.sourceMatterRevision;
                field->liveOverlayRevision = coldSlot.liveOverlayRevision;
                field->signedDistanceHalfValues.resize(localCollisionFieldTotalSampleCount);
                std::memcpy(field->signedDistanceHalfValues.data(), mapped, localCollisionFieldByteSize);
                field->authoritativeGpuVolumetricField = true;
                field->valid = true;
                if (!latestField_ || field->fieldRevision >= latestField_->fieldRevision) {
                    latestField_ = std::move(field);
                }
            } catch (const std::exception& error) {
                std::fprintf(stderr, "[sparse-sdf] Collision bubble harvest failed: %s\n", error.what());
            }
            SDL_UnmapGPUTransferBuffer(device_, coldSlot.downloadTransferBuffer);
        }
    } else {
        ++telemetry_.discardedStaleReadbackCount;
    }
    SDL_ReleaseGPUFence(device_, hotSlot.pendingFence);
    hotSlot.pendingFence = nullptr;
    hotSlot.inFlight = false;
    ++telemetry_.completedAsyncReadbackCount;
    refreshInFlightTelemetry();
}

void CollisionBubbleReadbackController::pollCompletedReadbacks() noexcept {
    if (!initialized_ || device_ == nullptr) {
        return;
    }
    for (std::size_t slotIndex = 0U; slotIndex < slotCount; ++slotIndex) {
        const CollisionBubbleReadbackSlotHot& hotSlot = hotSlots_[slotIndex];
        if (hotSlot.inFlight && hotSlot.pendingFence != nullptr && SDL_QueryGPUFence(device_, hotSlot.pendingFence)) {
            harvestCompletedSlot(slotIndex);
        }
    }
}

void CollisionBubbleReadbackController::requestRefreshIfNeeded(
    glm::vec3 bubbleCenterChartMeters, glm::dvec3 chartUp, glm::dvec3 chartEast, double planetRadiusMeters,
    std::uint64_t sourceMatterRevision, std::uint64_t liveOverlayRevision, bool forceAsynchronousRefresh,
    const engine::predictiveStreaming::PredictiveStreamingMotion& streamingMotion) noexcept {
    if (!initialized_) {
        return;
    }
    const bool validInFlight = hasValidInFlightSlot();
    const bool needsInitial = !hasDispatchedAny_ || ((!latestField_ || !latestField_->valid) && !validInFlight);
    const bool chartFrameChanged = glm::dot(chartUp, lastDispatchedChartUp_) < 1.0 - 1.0e-12 ||
                                   glm::dot(chartEast, lastDispatchedChartEast_) < 1.0 - 1.0e-12;
    const bool revisionChanged = sourceMatterRevision != lastDispatchedSourceMatterRevision_ ||
                                 liveOverlayRevision != lastDispatchedLiveOverlayRevision_;
    const glm::dvec2 driftEastSouthMeters{
        static_cast<double>(bubbleCenterChartMeters.x - lastDispatchedCenterMeters_.x),
        static_cast<double>(bubbleCenterChartMeters.z - lastDispatchedCenterMeters_.z),
    };
    const double horizontalDrift = std::hypot(driftEastSouthMeters.x, driftEastSouthMeters.y);
    const float verticalDrift = std::abs(bubbleCenterChartMeters.y - lastDispatchedCenterMeters_.y);

    // Tighten the forward-axis async DMA prefetch threshold smoothly from 4.5 m (stationary) down to 2.5 m at 120 m/s
    // so rapid flight triggers the 3-slot async readback before approaching the leading edge of the collision bubble.
    bool horizontalDriftedEnough =
        horizontalDrift >= static_cast<double>(sparseSdfCollisionBubbleHorizontalPrefetchMeters);
    if (!horizontalDriftedEnough) {
        const glm::dvec2 horizontalVelocity{streamingMotion.velocityMetersPerSecond.x,
                                            streamingMotion.velocityMetersPerSecond.z};
        const glm::dvec2 horizontalForward =
            streamingMotion.hasForwardDirection
                ? glm::dvec2{streamingMotion.forwardDirectionUnit.x, streamingMotion.forwardDirectionUnit.z}
                : glm::dvec2{0.0, 0.0};
        engine::predictiveStreaming::PredictiveStreamingParameters triggerParameters{};
        triggerParameters.baseRadiusMeters = static_cast<double>(sparseSdfCollisionBubbleHorizontalPrefetchMeters);
        triggerParameters.safetyBubbleRadiusMeters = 0.0;
        triggerParameters.lookaheadSeconds = 0.0;
        triggerParameters.maximumLeadOffsetMeters = 0.0;
        triggerParameters.stationaryViewBiasFraction = 0.0;
        const engine::predictiveStreaming::PredictiveStreamingFocus triggerFocus =
            engine::predictiveStreaming::predictStreamingFocusHorizontal(
                {static_cast<double>(lastDispatchedCenterMeters_.x),
                 static_cast<double>(lastDispatchedCenterMeters_.z)},
                horizontalVelocity, horizontalForward, triggerParameters);
        if (triggerFocus.directionalActive && triggerFocus.speedStretchFactor > 0.0) {
            const double forwardTriggerMeters = static_cast<double>(sparseSdfCollisionBubbleHorizontalPrefetchMeters) -
                                                2.0 * triggerFocus.speedStretchFactor;
            const double lateralTriggerMeters = static_cast<double>(sparseSdfCollisionBubbleHorizontalPrefetchMeters);
            const double longitudinalDriftMeters = driftEastSouthMeters.x * triggerFocus.travelAxisUnit.x +
                                                   driftEastSouthMeters.y * triggerFocus.travelAxisUnit.z;
            const double lateralDriftSquaredMeters =
                std::max(horizontalDrift * horizontalDrift - longitudinalDriftMeters * longitudinalDriftMeters, 0.0);
            const double activeLongitudinalTriggerMeters =
                longitudinalDriftMeters >= 0.0 ? std::max(forwardTriggerMeters, 2.0) : lateralTriggerMeters;
            const double normalizedDriftSquared =
                (longitudinalDriftMeters / activeLongitudinalTriggerMeters) *
                    (longitudinalDriftMeters / activeLongitudinalTriggerMeters) +
                lateralDriftSquaredMeters / (lateralTriggerMeters * lateralTriggerMeters);
            horizontalDriftedEnough = normalizedDriftSquared >= 1.0;
        }
    }
    const bool driftedEnough =
        horizontalDriftedEnough || verticalDrift >= sparseSdfCollisionBubbleVerticalPrefetchMeters;
    const bool forcedWithoutMatchingInFlight =
        forceAsynchronousRefresh && (!validInFlight || horizontalDrift >= 0.5 || verticalDrift >= 0.5f);
    if (needsInitial || chartFrameChanged || revisionChanged || driftedEnough || forcedWithoutMatchingInFlight) {
        hasQueuedDispatch_ = true;
        queuedCenterMeters_ = bubbleCenterChartMeters;
        queuedChartUp_ = chartUp;
        queuedChartEast_ = chartEast;
        queuedPlanetRadiusMeters_ = planetRadiusMeters;
        queuedSourceMatterRevision_ = sourceMatterRevision;
        queuedLiveOverlayRevision_ = liveOverlayRevision;
    }
}

void CollisionBubbleReadbackController::dispatchQueuedReadbackAfterSubmit(
    const SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUBuffer* stackRecipesBuffer, SDL_GPUBuffer* stratigraphyRecordsBuffer) noexcept {
    if (!initialized_ || device_ == nullptr) {
        return;
    }

    pollCompletedReadbacks();
    if (!hasQueuedDispatch_ || evaluateBubblePipeline_ == nullptr || columnContextClipmapBuffer == nullptr ||
        stackRecipesBuffer == nullptr || stratigraphyRecordsBuffer == nullptr) {
        return;
    }

    std::size_t freeSlotIndex = slotCount;
    for (std::size_t offset = 0U; offset < slotCount; ++offset) {
        const std::size_t candidateIndex = (nextSlotIndex_ + offset) % slotCount;
        if (!hotSlots_[candidateIndex].inFlight) {
            freeSlotIndex = candidateIndex;
            break;
        }
    }
    if (freeSlotIndex >= slotCount) {
        // All 3 triple-buffered ring slots are actively draining on GPU; keep the newest queued request coalesced for
        // the next frame with zero main-thread stalls.
        ++telemetry_.coalescedRingBusyRequestCount;
        return;
    }
    CollisionBubbleReadbackSlotHot& hotSlot = hotSlots_[freeSlotIndex];
    CollisionBubbleReadbackSlotCold& coldSlot = coldSlots_[freeSlotIndex];

    // Snap bubble origin to 0.5 m grid steps centered around the player.
    constexpr float spacingFloat = static_cast<float>(localCollisionFieldVoxelSpacingMeters);
    const float halfSpanX = 0.5f * static_cast<float>(localCollisionFieldSamplesX - 1U) * spacingFloat;
    const float halfSpanY = 0.5f * static_cast<float>(localCollisionFieldSamplesY - 1U) * spacingFloat;
    const float halfSpanZ = 0.5f * static_cast<float>(localCollisionFieldSamplesZ - 1U) * spacingFloat;
    const glm::vec3 snappedOrigin{
        std::floor((queuedCenterMeters_.x - halfSpanX) / spacingFloat) * spacingFloat,
        std::floor((queuedCenterMeters_.y - halfSpanY) / spacingFloat) * spacingFloat,
        std::floor((queuedCenterMeters_.z - halfSpanZ) / spacingFloat) * spacingFloat,
    };

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device_);
    if (commandBuffer == nullptr) {
        return;
    }

    const SDL_GPUStorageBufferReadWriteBinding outputBinding{coldSlot.gpuStorageBuffer, true, 0U, 0U, 0U};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
    if (computePass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return;
    }

    const CollisionBubbleUniforms bubbleUniforms{
        .originChartAndSpacingMeters = {snappedOrigin.x, snappedOrigin.y, snappedOrigin.z, spacingFloat},
        .gridDimensionsAndReserved = {localCollisionFieldSamplesX, localCollisionFieldSamplesY,
                                      localCollisionFieldSamplesZ, 0U},
    };
    const std::array<SDL_GPUBuffer*, 3U> readOnlyBuffers{columnContextClipmapBuffer, stackRecipesBuffer,
                                                         stratigraphyRecordsBuffer};
    SDL_BindGPUComputePipeline(computePass, evaluateBubblePipeline_);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(),
                                     static_cast<std::uint32_t>(readOnlyBuffers.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &bubbleUniforms, sizeof(bubbleUniforms));
    // Threadgroup (8, 8, 1); each thread evaluates one (x, z) column and packs even/odd X pairs in groupshared memory.
    constexpr std::uint32_t groupCountX = (localCollisionFieldSamplesX + 7U) / 8U;
    constexpr std::uint32_t groupCountZ = (localCollisionFieldSamplesZ + 7U) / 8U;
    SDL_DispatchGPUCompute(computePass, groupCountX, groupCountZ, 1U);
    SDL_EndGPUComputePass(computePass);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return;
    }
    const SDL_GPUBufferRegion sourceRegion{coldSlot.gpuStorageBuffer, 0U,
                                           static_cast<std::uint32_t>(localCollisionFieldByteSize)};
    const SDL_GPUTransferBufferLocation destinationLocation{coldSlot.downloadTransferBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return;
    }

    hotSlot.pendingFence = fence;
    coldSlot.originChartMeters = snappedOrigin;
    coldSlot.chartUp = queuedChartUp_;
    coldSlot.chartEast = queuedChartEast_;
    coldSlot.planetRadiusMeters = queuedPlanetRadiusMeters_;
    hotSlot.revision = nextRevisionNumber_++;
    coldSlot.sourceMatterRevision = queuedSourceMatterRevision_;
    coldSlot.liveOverlayRevision = queuedLiveOverlayRevision_;
    hotSlot.inFlight = true;
    nextSlotIndex_ = (freeSlotIndex + 1U) % slotCount;

    lastDispatchedCenterMeters_ = queuedCenterMeters_;
    lastDispatchedChartUp_ = queuedChartUp_;
    lastDispatchedChartEast_ = queuedChartEast_;
    lastDispatchedSourceMatterRevision_ = queuedSourceMatterRevision_;
    lastDispatchedLiveOverlayRevision_ = queuedLiveOverlayRevision_;
    hasDispatchedAny_ = true;
    hasQueuedDispatch_ = false;
    ++telemetry_.submittedAsyncReadbackCount;
    refreshInFlightTelemetry();
}

} // namespace derivean::terrain::sparseSdf
