#pragma once

#include "history/constant/HistoryConstants.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::history {

// Per-worker reusable 64-byte-aligned linear bump arena for Highway SIMD scratch buffers.
// Fast path bumps a single contiguous buffer with zero locking; reset() reclaims and poisons
// the entire released span under AddressSanitizer in O(1).
class ScratchArena final {
  public:
    ScratchArena() noexcept;
    explicit ScratchArena(std::size_t initialCapacityBytes,
                          std::size_t maximumCapacityBytes = defaultMaximumArenaBytes) noexcept;
    ~ScratchArena() noexcept;

    ScratchArena(const ScratchArena&) = delete;
    ScratchArena& operator=(const ScratchArena&) = delete;
    ScratchArena(ScratchArena&& other) noexcept;
    ScratchArena& operator=(ScratchArena&& other) noexcept;

    [[nodiscard]] void* allocateBytes(std::size_t byteCount,
                                      std::size_t alignmentBytes = historyCacheLineAlignmentBytes) noexcept;

    template <typename Element>
    [[nodiscard]] Element* allocateAligned(std::size_t elementCount,
                                           std::size_t alignmentBytes = historyCacheLineAlignmentBytes) noexcept {
        if (elementCount == 0U || elementCount > (std::numeric_limits<std::size_t>::max() / sizeof(Element))) {
            return nullptr;
        }
        const std::size_t effectiveAlignment = std::max(alignmentBytes, alignof(Element));
        return static_cast<Element*>(allocateBytes(elementCount * sizeof(Element), effectiveAlignment));
    }

    void reset() noexcept;

    [[nodiscard]] std::size_t usedBytes() const noexcept {
        return usedBytes_;
    }

    [[nodiscard]] std::size_t capacityBytes() const noexcept {
        return primaryCapacityBytes_;
    }

    [[nodiscard]] std::size_t highWaterMarkBytes() const noexcept {
        return highWaterMarkBytes_;
    }

    [[nodiscard]] std::size_t maximumCapacityBytes() const noexcept {
        return maximumCapacityBytes_;
    }

  private:
    struct OverflowBlock {
        std::byte* storage = nullptr;
        std::size_t capacityBytes = 0U;
    };

    void releaseStorage() noexcept;
    void releaseOverflowBlocks() noexcept;
    [[nodiscard]] bool allocatePrimaryBuffer(std::size_t targetCapacityBytes) noexcept;

    std::size_t maximumCapacityBytes_ = defaultMaximumArenaBytes;
    std::byte* primaryStorage_ = nullptr;
    std::size_t primaryCapacityBytes_ = 0U;
    std::size_t primaryOffsetBytes_ = 0U;
    std::size_t overflowAllocatedBytes_ = 0U;
    std::size_t usedBytes_ = 0U;
    std::size_t totalCommittedBytes_ = 0U;
    std::size_t highWaterMarkBytes_ = 0U;
    std::vector<OverflowBlock> overflowBlocks_{};
};

} // namespace derivean::simulation::history
