#pragma once

#include "async-readback/schema/AsyncGpuReadbackRingTelemetry.hpp"
#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "predictive-streaming/schema/PredictiveStreamingMotion.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/CollisionBubbleReadbackSlotCold.hpp"
#include "sparse-sdf/schema/CollisionBubbleReadbackSlotHot.hpp"
#include "sparse-sdf/schema/CollisionBubbleUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::terrain::sparseSdf {

// Triple-buffered fence-free async 288 KiB (48x64x48 @ 0.5 m binary16) GPU->CPU Jolt collision bubble readback service
// using SDL_DownloadFromGPUBuffer + non-blocking SDL_QueryGPUFence polling (0.00 ms main-thread GPU stall).
// Runs EvaluateCollisionBubbleSdf.comp (single-source Slang VolumeStack SDF, zero C++ mirror), coalescing superseded
// requests gracefully whenever all 3 ring slots are in flight.
class CollisionBubbleReadbackController final {
  public:
    CollisionBubbleReadbackController() = default;
    ~CollisionBubbleReadbackController();
    CollisionBubbleReadbackController(const CollisionBubbleReadbackController&) = delete;
    CollisionBubbleReadbackController& operator=(const CollisionBubbleReadbackController&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* device, SDL_GPUComputePipeline* evaluateBubblePipeline) noexcept;
    void release() noexcept;
    void invalidate(bool preserveLatestField = false) noexcept;

    // Non-blocking poll via SDL_QueryGPUFence harvesting any completed 288 KiB readback into latestCollisionField().
    void pollCompletedReadbacks() noexcept;

    // Records desire to refresh collision bubble once the current main frame's ColumnContextClipmap upload submits.
    void requestRefreshIfNeeded(
        glm::vec3 bubbleCenterChartMeters, glm::dvec3 chartUp, glm::dvec3 chartEast, double planetRadiusMeters,
        std::uint64_t sourceMatterRevision, std::uint64_t liveOverlayRevision, bool forceAsynchronousRefresh = false,
        const engine::predictiveStreaming::PredictiveStreamingMotion& streamingMotion = {}) noexcept;

    // Executes queued 288 KiB compute + SDL_DownloadFromGPUBuffer on a dedicated command buffer right after the main
    // frame submits so ColumnContextClipmap is already resident on the GPU queue (zero main-thread fence waits!).
    void dispatchQueuedReadbackAfterSubmit(const SparseSdfGridUniforms& gridUniforms,
                                           SDL_GPUBuffer* columnContextClipmapBuffer, SDL_GPUBuffer* stackRecipesBuffer,
                                           SDL_GPUBuffer* stratigraphyRecordsBuffer) noexcept;

    [[nodiscard]] std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField>
    latestCollisionField() const noexcept {
        return latestField_;
    }

    [[nodiscard]] bool hasInFlightReadback() const noexcept {
        for (const CollisionBubbleReadbackSlotHot& hotSlot : hotSlots_) {
            if (hotSlot.inFlight) {
                return true;
            }
        }
        return false;
    }

    [[nodiscard]] asyncReadback::AsyncGpuReadbackRingTelemetry readbackTelemetry() const noexcept {
        return telemetry_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return initialized_
                   ? static_cast<std::size_t>(slotCount) * 2U * engine::surfaceExplorer::localCollisionFieldByteSize
                   : 0U;
    }

  private:
    static constexpr std::size_t slotCount = 3U;

    void harvestCompletedSlot(std::size_t slotIndex) noexcept;
    void refreshInFlightTelemetry() noexcept;
    [[nodiscard]] bool hasValidInFlightSlot() const noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* evaluateBubblePipeline_ = nullptr;
    // Compact 72-byte hot fence/status ring fitting inside one Apple Silicon 128-byte cache line.
    alignas(
        engine::concurrency::cacheLineAlignmentBytes) std::array<CollisionBubbleReadbackSlotHot, slotCount> hotSlots_{};
    std::size_t nextSlotIndex_ = 0U;
    std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField> latestField_;
    asyncReadback::AsyncGpuReadbackRingTelemetry telemetry_{};

    glm::vec3 lastDispatchedCenterMeters_{0.0f, 0.0f, 0.0f};
    glm::dvec3 lastDispatchedChartUp_{0.0, 1.0, 0.0};
    glm::dvec3 lastDispatchedChartEast_{1.0, 0.0, 0.0};
    std::uint64_t lastDispatchedSourceMatterRevision_ = 0U;
    std::uint64_t lastDispatchedLiveOverlayRevision_ = 0U;
    std::uint64_t nextRevisionNumber_ = 1U;
    std::uint64_t minimumValidRevision_ = 0U;
    bool hasDispatchedAny_ = false;
    bool hasQueuedDispatch_ = false;
    glm::vec3 queuedCenterMeters_{0.0f, 0.0f, 0.0f};
    glm::dvec3 queuedChartUp_{0.0, 1.0, 0.0};
    glm::dvec3 queuedChartEast_{1.0, 0.0, 0.0};
    double queuedPlanetRadiusMeters_ = 0.0;
    std::uint64_t queuedSourceMatterRevision_ = 0U;
    std::uint64_t queuedLiveOverlayRevision_ = 0U;
    bool initialized_ = false;

    // Cold GPU buffer handles and chart-frame capture metadata touched strictly during dispatch/harvest/release.
    std::array<CollisionBubbleReadbackSlotCold, slotCount> coldSlots_{};
};

} // namespace derivean::terrain::sparseSdf
