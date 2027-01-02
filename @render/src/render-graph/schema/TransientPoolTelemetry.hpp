#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::renderGraph {

// Read-only VRAM savings, steady-state allocation, and async-compute overlap telemetry reported by
// TransientGpuResourcePool.
struct TransientPoolTelemetry {
    std::size_t logicalTransientBytes = 0U;
    std::size_t aliasedPhysicalBytes = 0U;
    std::size_t poolOwnedPhysicalBytes = 0U;
    std::size_t savedTransientBytes = 0U;
    double transientReductionPercent = 0.0;
    std::uint32_t logicalTextureCount = 0U;
    std::uint32_t logicalBufferCount = 0U;
    std::uint32_t aliasedTextureSlotCount = 0U;
    std::uint32_t aliasedBufferSlotCount = 0U;
    std::uint32_t poolRecompilationCount = 0U;
    std::uint32_t totalGpuAllocationEvents = 0U;
    std::uint32_t steadyStatePerFrameAllocations = 0U;
    std::uint32_t overlapViolationCount = 0U;
    std::uint32_t waveAliasingViolationCount = 0U;
    std::uint32_t executionWaveCount = 0U;
    std::uint32_t overlappedWaveCount = 0U;
    std::uint32_t asyncComputeOverlappedPassCount = 0U;
    std::uint32_t crossQueueSyncPointCount = 0U;
    std::uint32_t eliminatedComputeBarrierCount = 0U;
    std::uint32_t asyncComputeCommandBufferCount = 0U;
    std::uint32_t unresolvedHazardCount = 0U;
    bool aliasingEnabled = true;
    bool asyncComputeOverlapEnabled = false;
};

} // namespace derivean::render::renderGraph
