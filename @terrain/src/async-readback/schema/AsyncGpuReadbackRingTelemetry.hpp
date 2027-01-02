#pragma once

#include <cstdint>

namespace derivean::terrain::asyncReadback {

// Lightweight telemetry for triple-buffered fence-free SDL_QueryGPUFence async DMA readback rings.
struct AsyncGpuReadbackRingTelemetry {
    double mainThreadReadbackWaitMilliseconds = 0.0;
    std::uint32_t asyncReadbackRingSlotCapacity = 3U;
    std::uint32_t asyncReadbackRingSlotsInFlight = 0U;
    std::uint32_t peakAsyncReadbackRingSlotsInFlight = 0U;
    std::uint64_t submittedAsyncReadbackCount = 0U;
    std::uint64_t completedAsyncReadbackCount = 0U;
    std::uint64_t discardedStaleReadbackCount = 0U;
    std::uint64_t coalescedRingBusyRequestCount = 0U;
    std::uint64_t blockingFenceWaitCount = 0U;
};

} // namespace derivean::terrain::asyncReadback
