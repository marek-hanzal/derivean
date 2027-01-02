#pragma once

#include <cstdint>

namespace derivean::engine::planetPersistence {

// Lock-free telemetry snapshot for background Efficiency-core incremental `.drvdelta` autosave execution.
struct AsyncDeltaAutosaveTelemetry {
    std::uint64_t enqueuedCommandCount = 0U;
    std::uint64_t processedCommandCount = 0U;
    std::uint64_t droppedOverflowCommandCount = 0U;
    std::uint64_t completedFlushCount = 0U;
    std::uint64_t failedFlushCount = 0U;
    std::uint64_t lastCompletedFlushSequence = 0U;
    bool workerRoutedToEfficiencyCore = false;
};

} // namespace derivean::engine::planetPersistence
