#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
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

// Double-buffered async 288 KiB (48x64x48 @ 0.5 m binary16) GPU->CPU Jolt collision bubble readback service using
// SDL_DownloadFromGPUBuffer + SDL_QueryGPUFence. Runs EvaluateCollisionBubbleSdf.comp (single-source Slang VolumeStack
// SDF, zero C++ mirror!), triggering non-blocking async prefetch on > 4.5 m horizontal / > 2.5 m vertical movement and
// one-shot sync readback on initial walking landing, mode switch, teleport, chart re-anchor, or margin escape.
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
    void requestRefreshIfNeeded(glm::vec3 bubbleCenterChartMeters, glm::dvec3 chartUp, glm::dvec3 chartEast,
                                double planetRadiusMeters, std::uint64_t sourceMatterRevision,
                                std::uint64_t liveOverlayRevision, bool requireImmediateBlockingSync) noexcept;

    // Executes queued 288 KiB compute + SDL_DownloadFromGPUBuffer on a dedicated command buffer right after the main
    // frame submits so ColumnContextClipmap is already resident on the GPU queue (zero frame stalls during movement!).
    void dispatchQueuedReadbackAfterSubmit(const SparseSdfGridUniforms& gridUniforms,
                                           SDL_GPUBuffer* columnContextClipmapBuffer, SDL_GPUBuffer* stackRecipesBuffer,
                                           SDL_GPUBuffer* stratigraphyRecordsBuffer) noexcept;

    [[nodiscard]] std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField>
    latestCollisionField() const noexcept {
        return latestField_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return initialized_
                   ? static_cast<std::size_t>(slotCount) * 2U * engine::surfaceExplorer::localCollisionFieldByteSize
                   : 0U;
    }

  private:
    static constexpr std::size_t slotCount = 2U;

    struct ReadbackSlot {
        SDL_GPUBuffer* gpuStorageBuffer = nullptr;
        SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
        SDL_GPUFence* pendingFence = nullptr;
        glm::vec3 originChartMeters{0.0f, 0.0f, 0.0f};
        glm::dvec3 chartUp{0.0, 1.0, 0.0};
        glm::dvec3 chartEast{1.0, 0.0, 0.0};
        double planetRadiusMeters = 0.0;
        std::uint64_t revision = 0U;
        std::uint64_t sourceMatterRevision = 0U;
        std::uint64_t liveOverlayRevision = 0U;
        bool inFlight = false;
    };

    void harvestCompletedSlot(ReadbackSlot& slot) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* evaluateBubblePipeline_ = nullptr;
    std::array<ReadbackSlot, slotCount> slots_{};
    std::size_t nextSlotIndex_ = 0U;
    std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField> latestField_;

    glm::vec3 lastDispatchedCenterMeters_{0.0f, 0.0f, 0.0f};
    glm::dvec3 lastDispatchedChartUp_{0.0, 1.0, 0.0};
    glm::dvec3 lastDispatchedChartEast_{1.0, 0.0, 0.0};
    std::uint64_t lastDispatchedSourceMatterRevision_ = 0U;
    std::uint64_t lastDispatchedLiveOverlayRevision_ = 0U;
    std::uint64_t nextRevisionNumber_ = 1U;
    std::uint64_t minimumValidRevision_ = 0U;
    bool hasDispatchedAny_ = false;
    bool hasQueuedDispatch_ = false;
    bool queuedBlockingSync_ = false;
    glm::vec3 queuedCenterMeters_{0.0f, 0.0f, 0.0f};
    glm::dvec3 queuedChartUp_{0.0, 1.0, 0.0};
    glm::dvec3 queuedChartEast_{1.0, 0.0, 0.0};
    double queuedPlanetRadiusMeters_ = 0.0;
    std::uint64_t queuedSourceMatterRevision_ = 0U;
    std::uint64_t queuedLiveOverlayRevision_ = 0U;
    bool initialized_ = false;
};

} // namespace derivean::terrain::sparseSdf
