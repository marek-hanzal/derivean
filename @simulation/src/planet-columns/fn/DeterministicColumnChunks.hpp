#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::simulation::planetColumns {

inline constexpr std::size_t deterministicColumnChunkSize = 512U;
inline constexpr std::size_t deterministicEdgeChunkSize = 1024U;
inline constexpr std::size_t deterministicLargeColumnChunkSize = 1281U;
inline constexpr std::size_t deterministicLargeEdgeChunkSize = 3840U;
inline constexpr std::size_t deterministicStackChunkCapacity = 128U;

// Stack-first, heap-fallback buffer for per-chunk deterministic reductions (zero heap allocation when
// chunkCount <= deterministicStackChunkCapacity). Encapsulates storage-selector invariants across copy/move.
template <typename ElementType> class DeterministicChunkBuffer {
  public:
    explicit DeterministicChunkBuffer(std::size_t chunkCount, const ElementType& initialValue = ElementType{})
        : count_(chunkCount) {
        if (count_ > deterministicStackChunkCapacity) {
            heapStorage_.assign(count_, initialValue);
        } else {
            std::fill_n(stackStorage_.data(), count_, initialValue);
        }
    }

    DeterministicChunkBuffer(const DeterministicChunkBuffer&) = default;
    DeterministicChunkBuffer& operator=(const DeterministicChunkBuffer&) = default;

    DeterministicChunkBuffer(DeterministicChunkBuffer&& other) noexcept(
        std::is_nothrow_move_constructible_v<ElementType>)
        : count_(std::exchange(other.count_, 0U)), stackStorage_(std::move(other.stackStorage_)),
          heapStorage_(std::move(other.heapStorage_)) {
    }

    DeterministicChunkBuffer& operator=(DeterministicChunkBuffer&& other) noexcept(
        std::is_nothrow_move_assignable_v<ElementType>) {
        if (this != &other) {
            count_ = std::exchange(other.count_, 0U);
            stackStorage_ = std::move(other.stackStorage_);
            heapStorage_ = std::move(other.heapStorage_);
        }
        return *this;
    }

    [[nodiscard]] ElementType* data() noexcept {
        return (count_ > deterministicStackChunkCapacity) ? heapStorage_.data() : stackStorage_.data();
    }

    [[nodiscard]] const ElementType* data() const noexcept {
        return (count_ > deterministicStackChunkCapacity) ? heapStorage_.data() : stackStorage_.data();
    }

    [[nodiscard]] ElementType& operator[](std::size_t index) noexcept {
        assert(index < count_);
        return data()[index];
    }

    [[nodiscard]] const ElementType& operator[](std::size_t index) const noexcept {
        assert(index < count_);
        return data()[index];
    }

    [[nodiscard]] std::span<ElementType> span() noexcept {
        return {data(), count_};
    }

    [[nodiscard]] std::span<const ElementType> span() const noexcept {
        return {data(), count_};
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return count_;
    }

  private:
    std::size_t count_ = 0U;
    std::array<ElementType, deterministicStackChunkCapacity> stackStorage_{};
    std::vector<ElementType> heapStorage_;
};

// Selects a chunk size solely from itemCount (independent of thread count) so L6 (40,962 cells / 122,880 edges)
// divides cleanly into 32 balanced work chunks with zero tail imbalance while preserving bitwise 1T == NT parity.
[[nodiscard]] inline std::size_t chooseDeterministicColumnChunkSize(std::size_t cellCount) noexcept {
    return cellCount >= 16384U ? deterministicLargeColumnChunkSize : deterministicColumnChunkSize;
}

[[nodiscard]] inline std::size_t chooseDeterministicEdgeChunkSize(std::size_t edgeCount) noexcept {
    return edgeCount >= 49152U ? deterministicLargeEdgeChunkSize : deterministicEdgeChunkSize;
}

[[nodiscard]] inline std::size_t computeDeterministicChunkCount(std::size_t itemCount, std::size_t chunkSize) noexcept {
    if (itemCount == 0U || chunkSize == 0U) {
        return 0U;
    }
    return (itemCount + chunkSize - 1U) / chunkSize;
}

// Dispatches contiguous index chunks across WorkQueue while preserving identical chunk boundaries on 1T and NT so
// chunked CompensatedSum reductions and floating-point accumulation trees stay bitwise identical across thread counts.
template <typename Callback>
inline void dispatchDeterministicChunks(std::size_t itemCount, std::size_t chunkSize, core::WorkQueue* workQueue,
                                        Callback&& callback) {
    const std::size_t chunkCount = computeDeterministicChunkCount(itemCount, chunkSize);
    if (chunkCount == 0U) {
        return;
    }
    const auto executeChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginIndex = chunkIndex * chunkSize;
        const std::size_t endIndex = std::min(itemCount, beginIndex + chunkSize);
        callback(chunkIndex, beginIndex, endIndex);
    };
    // Keep tiny <= 3 chunk grids (L1-L3) serial while preserving identical chunk boundaries and reduction order so
    // 1T == NT stays 100% bitwise identical without multi-worker OS wakeup thrashing.
    if (workQueue != nullptr && chunkCount >= 4U) {
        workQueue->runBatch(chunkCount, executeChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            executeChunk(chunkIndex);
        }
    }
}

[[nodiscard]] inline double sumDeterministicChunkTotals(std::span<const double> chunkTotals) noexcept {
    world::CompensatedSum total{};
    for (const double value : chunkTotals) {
        world::accumulate(total, value);
    }
    return world::combined(total);
}

// Computes the bitwise 1T == NT deterministic solid-angle-weighted spherical mean of a per-column scalar field.
[[nodiscard]] inline double computeSolidAngleWeightedMean(std::span<const double> cellSolidAnglesSteradians,
                                                          std::span<const double> values, double fallbackValue,
                                                          core::WorkQueue* workQueue = nullptr) {
    const std::size_t cellCount = std::min(cellSolidAnglesSteradians.size(), values.size());
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    if (chunkCount == 0U) {
        return fallbackValue;
    }
    DeterministicChunkBuffer<double> chunkWeightedSum(chunkCount, 0.0);
    DeterministicChunkBuffer<double> chunkSolidAngle(chunkCount, 0.0);
    double* weightedSumPointer = chunkWeightedSum.data();
    double* solidAnglePointer = chunkSolidAngle.data();
    dispatchDeterministicChunks(cellCount, chunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    world::CompensatedSum localWeighted{};
                                    world::CompensatedSum localSolidAngle{};
                                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                                        const double solidAngle = cellSolidAnglesSteradians[cellIndex];
                                        world::accumulate(localWeighted, solidAngle * values[cellIndex]);
                                        world::accumulate(localSolidAngle, solidAngle);
                                    }
                                    weightedSumPointer[chunkIndex] = world::combined(localWeighted);
                                    solidAnglePointer[chunkIndex] = world::combined(localSolidAngle);
                                });
    const double totalSolidAngle = sumDeterministicChunkTotals(chunkSolidAngle.span());
    return totalSolidAngle > 0.0 ? (sumDeterministicChunkTotals(chunkWeightedSum.span()) / totalSolidAngle)
                                 : fallbackValue;
}

} // namespace derivean::simulation::planetColumns
