#pragma once

#include <cstdint>

namespace derivean::render::unifiedMemory {

// Per-frame and cumulative upload ring telemetry for contract verification, diagnostics, and A/B benchmarking.
struct UnifiedMemoryUploadTelemetry {
    bool unifiedMemoryActive = false;
    bool forcedStagedFallbackActive = false;
    std::uint32_t activeFrameSlotIndex = 0U;
    std::uint32_t steadyStateTransferBufferAllocations = 0U;
    std::uint32_t totalTransferBufferAllocationsSinceInitialization = 0U;
    std::uint32_t stagedFallbackTransferBufferAllocationsThisFrame = 0U;
    std::uint32_t mapTransferBufferCallsThisFrame = 0U;
    std::uint32_t copyPassCountThisFrame = 0U;
    std::uint32_t coalescedUploadOperationsThisFrame = 0U;
    std::uint32_t coalescedCopyPassesSavedThisFrame = 0U;
    std::uint32_t elidedIdenticalUploadsThisFrame = 0U;
    std::uint64_t zeroCopyBytesPerFrame = 0ULL;
    std::uint64_t copyPassBytesExecutedThisFrame = 0ULL;
    std::uint64_t copyPassBytesSavedThisFrame = 0ULL;
    std::uint64_t totalRingAllocatedGpuBytes = 0ULL;
    double cpuUploadMicrosecondsThisFrame = 0.0;
    std::uint64_t completedFrameCount = 0ULL;
};

} // namespace derivean::render::unifiedMemory
