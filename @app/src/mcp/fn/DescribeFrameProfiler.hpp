#pragma once

#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"

#include <cstdint>
#include <nlohmann/json.hpp>
#include <span>
#include <string>

namespace derivean::application {

[[nodiscard]] inline nlohmann::json describeFrameProfilerZoneList(
    std::span<const engine::frameProfiler::FrameProfilerZoneSummary> zoneSummaries) {
    nlohmann::json zoneArray = nlohmann::json::array();
    for (const engine::frameProfiler::FrameProfilerZoneSummary& summary : zoneSummaries) {
        zoneArray.push_back(nlohmann::json{
            {"name", std::string{summary.zoneName}},
            {"identifier", std::to_string(summary.zoneIdentifier.value)},
            {"lastFrameMilliseconds", summary.lastFrameMilliseconds},
            {"fiftiethPercentileMilliseconds", summary.fiftiethPercentileMilliseconds},
            {"ninetyNinthPercentileMilliseconds", summary.ninetyNinthPercentileMilliseconds},
            {"maximumMilliseconds", summary.maximumMilliseconds},
            {"lastFrameCallCount", summary.lastFrameCallCount},
            {"rollingSampleCount", summary.rollingSampleCount},
        });
    }
    return zoneArray;
}

// Read-only JSON projection of FrameProfilerSnapshot for passive MCP game_get_state queries.
[[nodiscard]] inline nlohmann::json describeFrameProfilerSnapshot(
    const engine::frameProfiler::FrameProfilerSnapshot& snapshot) {
    return nlohmann::json{
        {"compileTimeEnabled", snapshot.compileTimeEnabled},
        {"frameSequenceNumber", snapshot.frameSequenceNumber},
        {"rollingFrameSampleCount", snapshot.rollingFrameSampleCount},
        {"lastFrameDurationMilliseconds", snapshot.lastFrameDurationMilliseconds},
        {"fiftiethPercentileFrameTimeMilliseconds", snapshot.fiftiethPercentileFrameTimeMilliseconds},
        {"ninetyFifthPercentileFrameTimeMilliseconds", snapshot.ninetyFifthPercentileFrameTimeMilliseconds},
        {"ninetyNinthPercentileFrameTimeMilliseconds", snapshot.ninetyNinthPercentileFrameTimeMilliseconds},
        {"lastCpuZonesTotalMilliseconds", snapshot.lastCpuZonesTotalMilliseconds},
        {"lastGpuZonesTotalMilliseconds", snapshot.lastGpuZonesTotalMilliseconds},
        {"mallocCountPerFrame", snapshot.mallocCountPerFrame},
        {"operatorNewCountPerFrame", snapshot.operatorNewCountPerFrame},
        {"externalAllocationCountPerFrame", snapshot.externalAllocationCountPerFrame},
        {"allocatedBytesPerFrame", snapshot.allocatedBytesPerFrame},
        {"rollingNinetyNinthPercentileMallocCount", snapshot.rollingNinetyNinthPercentileMallocCount},
        {"workQueueUtilization", snapshot.workQueueUtilization},
        {"workQueueActiveWorkerMilliseconds", snapshot.workQueueActiveWorkerMilliseconds},
        {"workQueueCompletedBatchCount", snapshot.workQueueCompletedBatchCount},
        {"workQueueInFlightThreadCount", snapshot.workQueueInFlightThreadCount},
        {"workQueueThreadCapacity", snapshot.workQueueThreadCapacity},
        {"overflowedZoneCount", snapshot.overflowedZoneCount},
        {"topCpuZones", describeFrameProfilerZoneList(std::span<const engine::frameProfiler::FrameProfilerZoneSummary>{
                            snapshot.topCpuZones.data(), snapshot.topCpuZoneCount})},
        {"topGpuZones", describeFrameProfilerZoneList(std::span<const engine::frameProfiler::FrameProfilerZoneSummary>{
                            snapshot.topGpuZones.data(), snapshot.topGpuZoneCount})},
    };
}

} // namespace derivean::application
