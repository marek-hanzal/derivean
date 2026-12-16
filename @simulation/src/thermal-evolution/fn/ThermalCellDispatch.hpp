#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <mutex>
#include <optional>
#include <string>
#include <utility>

namespace derivean::simulation::thermalEvolution {

// Captures the lowest-index deterministic error message across parallel thermal cell ranges.
struct FirstCellErrorRecorder {
    std::atomic<std::size_t> firstFailedCell;
    std::mutex mutex;
    std::optional<std::string> message;

    explicit FirstCellErrorRecorder(std::size_t totalCells) noexcept : firstFailedCell(totalCells) {
    }

    void record(std::size_t cellIndex, std::string errorText) {
        const std::lock_guard lock{mutex};
        if (cellIndex < firstFailedCell.load(std::memory_order_relaxed)) {
            firstFailedCell.store(cellIndex, std::memory_order_relaxed);
            message = std::move(errorText);
        }
    }
};

template <typename Callback>
void dispatchThermalCellRanges(std::size_t totalCells, core::WorkQueue* workQueue, Callback&& callback) {
    constexpr std::size_t thermalCellChunkSize = 2048U;
    if (workQueue != nullptr && totalCells >= 2U * thermalCellChunkSize) {
        const std::size_t chunkCount = (totalCells + thermalCellChunkSize - 1U) / thermalCellChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t beginCell = chunkIndex * thermalCellChunkSize;
            const std::size_t endCell = std::min(beginCell + thermalCellChunkSize, totalCells);
            callback(beginCell, endCell);
        });
    } else {
        callback(0U, totalCells);
    }
}

} // namespace derivean::simulation::thermalEvolution
