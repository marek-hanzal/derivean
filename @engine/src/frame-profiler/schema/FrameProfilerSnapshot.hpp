#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/schema/FrameProfilerZoneSummary.hpp"

#include <array>
#include <cstdint>
#include <type_traits>

namespace derivean::engine::frameProfiler {

// Zero-allocation read-only telemetry snapshot published once per frame for F3 HUD and passive MCP queries.
struct FrameProfilerSnapshot {
    bool compileTimeEnabled = frameProfilerCompileTimeEnabled;
    std::uint64_t frameSequenceNumber = 0U;
    std::uint32_t rollingFrameSampleCount = 0U;
    double lastFrameDurationMilliseconds = 0.0;
    double fiftiethPercentileFrameTimeMilliseconds = 0.0;
    double ninetyFifthPercentileFrameTimeMilliseconds = 0.0;
    double ninetyNinthPercentileFrameTimeMilliseconds = 0.0;
    double lastCpuZonesTotalMilliseconds = 0.0;
    double lastGpuZonesTotalMilliseconds = 0.0;
    std::uint64_t mallocCountPerFrame = 0U;
    std::uint64_t operatorNewCountPerFrame = 0U;
    std::uint64_t externalAllocationCountPerFrame = 0U;
    std::uint64_t allocatedBytesPerFrame = 0U;
    std::uint64_t rollingNinetyNinthPercentileMallocCount = 0U;
    double workQueueUtilization = 0.0;
    double workQueueActiveWorkerMilliseconds = 0.0;
    std::uint32_t workQueueCompletedBatchCount = 0U;
    std::uint32_t workQueueInFlightThreadCount = 0U;
    std::uint32_t workQueueThreadCapacity = 1U;
    std::uint32_t topCpuZoneCount = 0U;
    std::array<FrameProfilerZoneSummary, frameProfilerTopZoneReportCapacity> topCpuZones{};
    std::uint32_t topGpuZoneCount = 0U;
    std::array<FrameProfilerZoneSummary, frameProfilerTopZoneReportCapacity> topGpuZones{};
    std::uint32_t overflowedZoneCount = 0U;
};

static_assert(std::is_trivially_copyable_v<FrameProfilerSnapshot>);

} // namespace derivean::engine::frameProfiler
