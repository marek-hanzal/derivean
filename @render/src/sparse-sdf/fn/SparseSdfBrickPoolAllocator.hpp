#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/ColumnContextClipmapUpdater.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::sparseSdf {

// Deterministic 4-ring toroidal 3D sparse brick pool allocator with coarse pre-pass height-envelope surface culling
// (zero VRAM slots allocated for empty air or deep buried bedrock) and a mandatory 3-frame CPU free-list eviction
// quarantine preventing in-flight GPU frame overwrites on persistent cycle=false atlas textures.
class SparseSdfBrickPoolAllocator final {
  public:
    SparseSdfBrickPoolAllocator();

    void reset() noexcept;

    // Releases quarantined slots older than 3 frames back into the free-list, plans newly entered/dirty toroidal bricks
    // across all 4 cascaded rings, culls air/buried interior BEFORE slot allocation, and emits indirection updates and
    // brick bake jobs respecting the deterministic per-frame budget (or full warm-fill when allowProgressiveStreaming
    // is false).
    void planFrameBrickStreaming(glm::vec3 observerChartMeters, float groundElevationUnderObserverMeters,
                                 const ColumnContextClipmapUpdater& clipmapUpdater, std::uint64_t currentFrameNumber,
                                 bool forceFullRebuild, bool allowProgressiveStreaming,
                                 std::vector<SparseSdfIndirectionUpdate>& indirectionUpdatesOut,
                                 std::vector<SparseSdfBrickBakeJob>& bakeJobsOut);

    [[nodiscard]] const std::array<glm::ivec3, sparseSdfRingCount>& ringOrigins() const noexcept {
        return ringOrigins_;
    }

    [[nodiscard]] std::uint32_t activeAllocatedSlotCount() const noexcept {
        return activeAllocatedSlotCount_;
    }

    [[nodiscard]] std::uint32_t quarantinedSlotCount() const noexcept {
        std::uint32_t total = 0U;
        for (const auto& bucket : quarantineBuckets_) {
            total += static_cast<std::uint32_t>(bucket.size());
        }
        return total;
    }

    [[nodiscard]] bool hasPendingProgressiveBricks() const noexcept {
        return hasPendingProgressiveBricks_;
    }

    [[nodiscard]] bool isWarmedUp() const noexcept {
        return warmedUp_;
    }

  private:
    struct RingResidentTable {
        std::uint32_t dimHorizontal = 32U;
        std::uint32_t dimVertical = 24U;
        float brickEdgeMeters = 1.0f;
        std::vector<std::uint32_t> slotByWrappedIndex;
        std::vector<glm::ivec3> coordByWrappedIndex;
        std::vector<std::uint8_t> populatedByWrappedIndex;
    };

    void releaseMaturedQuarantineSlots(std::uint64_t currentFrameNumber);
    void quarantineSlot(std::uint32_t slotIndex, std::uint64_t currentFrameNumber);

    std::array<RingResidentTable, sparseSdfRingCount> rings_{};
    std::array<glm::ivec3, sparseSdfRingCount> ringOrigins_{};
    std::array<bool, sparseSdfRingCount> ringInitialized_{};
    std::vector<std::uint32_t> freeSlotIndices_;
    std::array<std::vector<std::uint32_t>, sparseSdfSlotEvictionQuarantineFrames + 1U> quarantineBuckets_{};
    std::array<std::uint64_t, sparseSdfSlotEvictionQuarantineFrames + 1U> quarantineReleaseFrames_{};
    std::uint32_t activeAllocatedSlotCount_ = 0U;
    bool hasPendingProgressiveBricks_ = false;
    bool warmedUp_ = false;
};

} // namespace derivean::render::sparseSdf
