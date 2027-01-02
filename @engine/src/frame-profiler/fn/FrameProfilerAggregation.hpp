#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/fn/FrameProfilerStatistics.hpp"
#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"
#include "frame-profiler/schema/FrameProfilerThreadSlot.hpp"
#include "frame-profiler/schema/FrameProfilerTrackedZoneState.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

namespace derivean::engine::frameProfiler {

[[nodiscard]] inline FrameProfilerTrackedZoneState* findOrCreateTrackedZoneState(
    std::array<FrameProfilerTrackedZoneState, frameProfilerMaximumTrackedZones>& trackedZones,
    std::uint32_t& trackedZoneCount, std::uint32_t& overflowedTrackedZoneCount,
    stringIdentifier::StringIdentifier zoneIdentifier, std::string_view zoneName,
    FrameProfilerZoneDomain domain) noexcept {
    for (std::uint32_t index = 0U; index < trackedZoneCount; ++index) {
        if (trackedZones[index].zoneIdentifier == zoneIdentifier && trackedZones[index].domain == domain) {
            return &trackedZones[index];
        }
    }
    if (trackedZoneCount >= frameProfilerMaximumTrackedZones) {
        ++overflowedTrackedZoneCount;
        return nullptr;
    }
    FrameProfilerTrackedZoneState& created = trackedZones[trackedZoneCount++];
    created = FrameProfilerTrackedZoneState{
        .zoneIdentifier = zoneIdentifier,
        .zoneName = zoneName,
        .domain = domain,
    };
    return &created;
}

[[nodiscard]] inline double drainThreadSlotsIntoTrackedZones(
    std::array<FrameProfilerThreadSlot, frameProfilerMaximumThreadSlots>& threadSlots,
    std::array<FrameProfilerTrackedZoneState, frameProfilerMaximumTrackedZones>& trackedZones,
    std::uint32_t& trackedZoneCount, std::uint32_t& overflowedTrackedZoneCount,
    std::uint32_t& totalOverflowedCountOut) noexcept {
    double lastCpuZonesTotalMilliseconds = 0.0;
    for (FrameProfilerThreadSlot& slot : threadSlots) {
        totalOverflowedCountOut += slot.overflowedZoneCount.load(std::memory_order_relaxed);
        if (!slot.hasActivity.exchange(false, std::memory_order_acq_rel)) {
            continue;
        }
        for (AtomicZoneBucket& bucket : slot.buckets) {
            const std::uint64_t identifier = bucket.zoneIdentifier.load(std::memory_order_acquire);
            if (identifier == 0U || identifier == frameProfilerInitializingZoneSentinel) {
                continue;
            }
            const std::uint64_t durationNanoseconds =
                bucket.totalDurationNanoseconds.exchange(0U, std::memory_order_relaxed);
            const std::uint32_t calls = bucket.callCount.exchange(0U, std::memory_order_relaxed);
            if (calls == 0U && durationNanoseconds == 0U) {
                continue;
            }
            const char* namePointer = bucket.displayNamePointer.load(std::memory_order_relaxed);
            const std::uint32_t nameLength = bucket.displayNameLength.load(std::memory_order_relaxed);
            const std::string_view zoneName =
                namePointer != nullptr ? std::string_view{namePointer, nameLength} : std::string_view{"UnnamedZone"};
            if (FrameProfilerTrackedZoneState* entry = findOrCreateTrackedZoneState(
                    trackedZones, trackedZoneCount, overflowedTrackedZoneCount,
                    stringIdentifier::StringIdentifier{identifier}, zoneName, FrameProfilerZoneDomain::Cpu);
                entry != nullptr) {
                const double durationMilliseconds =
                    static_cast<double>(durationNanoseconds) * millisecondsPerNanosecond;
                entry->lastFrameMilliseconds += durationMilliseconds;
                entry->lastFrameCallCount += calls;
                lastCpuZonesTotalMilliseconds += durationMilliseconds;
            }
        }
    }
    return lastCpuZonesTotalMilliseconds;
}

[[nodiscard]] inline double mergeGpuAccumulatorsIntoTrackedZones(
    std::span<const FrameProfilerZoneAccumulator> gpuAccumulators,
    std::array<FrameProfilerTrackedZoneState, frameProfilerMaximumTrackedZones>& trackedZones,
    std::uint32_t& trackedZoneCount, std::uint32_t& overflowedTrackedZoneCount) noexcept {
    double lastGpuZonesTotalMilliseconds = 0.0;
    for (const FrameProfilerZoneAccumulator& accumulator : gpuAccumulators) {
        if (FrameProfilerTrackedZoneState* entry = findOrCreateTrackedZoneState(
                trackedZones, trackedZoneCount, overflowedTrackedZoneCount, accumulator.zoneIdentifier,
                accumulator.zoneName, FrameProfilerZoneDomain::Gpu);
            entry != nullptr) {
            const double durationMilliseconds =
                static_cast<double>(accumulator.totalNanoseconds) * millisecondsPerNanosecond;
            entry->lastFrameMilliseconds += durationMilliseconds;
            entry->lastFrameCallCount += accumulator.callCount;
            lastGpuZonesTotalMilliseconds += durationMilliseconds;
        }
    }
    return lastGpuZonesTotalMilliseconds;
}

inline void populateTopZoneSummariesIntoSnapshot(std::span<FrameProfilerTrackedZoneState> trackedZones,
                                                 FrameProfilerSnapshot& snapshotOut) noexcept {
    std::array<FrameProfilerZoneSummary, frameProfilerMaximumTrackedZones> cpuSummaries{};
    std::array<FrameProfilerZoneSummary, frameProfilerMaximumTrackedZones> gpuSummaries{};
    std::uint32_t cpuSummaryCount = 0U;
    std::uint32_t gpuSummaryCount = 0U;
    std::array<double, frameProfilerZoneHistoryCapacity> sortedZoneDurations{};

    for (FrameProfilerTrackedZoneState& entry : trackedZones) {
        entry.durationHistoryMilliseconds[entry.historyWriteIndex] = entry.lastFrameMilliseconds;
        entry.historyWriteIndex =
            (entry.historyWriteIndex + 1U) & static_cast<std::uint32_t>(frameProfilerZoneHistoryCapacity - 1U);
        if (entry.historySampleCount < frameProfilerZoneHistoryCapacity) {
            ++entry.historySampleCount;
        }
        entry.maximumMilliseconds = std::max(entry.maximumMilliseconds, entry.lastFrameMilliseconds);

        for (std::uint32_t sampleIndex = 0U; sampleIndex < entry.historySampleCount; ++sampleIndex) {
            sortedZoneDurations[sampleIndex] = entry.durationHistoryMilliseconds[sampleIndex];
        }
        std::sort(sortedZoneDurations.begin(),
                  sortedZoneDurations.begin() + static_cast<std::ptrdiff_t>(entry.historySampleCount));
        const std::span<const double> sortedZoneSpan{sortedZoneDurations.data(), entry.historySampleCount};
        const double fiftiethMilliseconds = evaluateNearestRankPercentileSorted(sortedZoneSpan, 0.50);
        const double ninetyNinthMilliseconds = evaluateNearestRankPercentileSorted(sortedZoneSpan, 0.99);
        if (ninetyNinthMilliseconds <= 0.0 && entry.lastFrameMilliseconds <= 0.0 && entry.lastFrameCallCount == 0U) {
            continue;
        }
        const FrameProfilerZoneSummary summary{
            .zoneIdentifier = entry.zoneIdentifier,
            .zoneName = entry.zoneName,
            .domain = entry.domain,
            .lastFrameCallCount = entry.lastFrameCallCount,
            .rollingSampleCount = entry.historySampleCount,
            .lastFrameMilliseconds = entry.lastFrameMilliseconds,
            .fiftiethPercentileMilliseconds = fiftiethMilliseconds,
            .ninetyNinthPercentileMilliseconds = ninetyNinthMilliseconds,
            .maximumMilliseconds = entry.maximumMilliseconds,
        };
        if (entry.domain == FrameProfilerZoneDomain::Cpu && cpuSummaryCount < frameProfilerMaximumTrackedZones) {
            cpuSummaries[cpuSummaryCount++] = summary;
        } else if (entry.domain == FrameProfilerZoneDomain::Gpu && gpuSummaryCount < frameProfilerMaximumTrackedZones) {
            gpuSummaries[gpuSummaryCount++] = summary;
        }
    }

    sortFrameProfilerZoneSummaries(std::span<FrameProfilerZoneSummary>{cpuSummaries.data(), cpuSummaryCount});
    sortFrameProfilerZoneSummaries(std::span<FrameProfilerZoneSummary>{gpuSummaries.data(), gpuSummaryCount});

    snapshotOut.topCpuZoneCount =
        std::min<std::uint32_t>(cpuSummaryCount, static_cast<std::uint32_t>(frameProfilerTopZoneReportCapacity));
    snapshotOut.topGpuZoneCount =
        std::min<std::uint32_t>(gpuSummaryCount, static_cast<std::uint32_t>(frameProfilerTopZoneReportCapacity));
    for (std::uint32_t index = 0U; index < snapshotOut.topCpuZoneCount; ++index) {
        snapshotOut.topCpuZones[index] = cpuSummaries[index];
    }
    for (std::uint32_t index = 0U; index < snapshotOut.topGpuZoneCount; ++index) {
        snapshotOut.topGpuZones[index] = gpuSummaries[index];
    }
}

inline void populateFrameHistoryPercentiles(
    const std::array<double, frameProfilerHistoryCapacity>& frameDurationHistoryMilliseconds,
    const std::array<std::uint64_t, frameProfilerHistoryCapacity>& frameMallocCountHistory, std::uint32_t sampleCount,
    FrameProfilerSnapshot& snapshotOut) noexcept {
    std::array<double, frameProfilerHistoryCapacity> sortedFrameDurations{};
    std::array<std::uint64_t, frameProfilerHistoryCapacity> sortedMallocCounts{};
    for (std::uint32_t index = 0U; index < sampleCount; ++index) {
        sortedFrameDurations[index] = frameDurationHistoryMilliseconds[index];
        sortedMallocCounts[index] = frameMallocCountHistory[index];
    }
    std::sort(sortedFrameDurations.begin(), sortedFrameDurations.begin() + static_cast<std::ptrdiff_t>(sampleCount));
    std::sort(sortedMallocCounts.begin(), sortedMallocCounts.begin() + static_cast<std::ptrdiff_t>(sampleCount));
    const std::span<const double> sortedDurationSpan{sortedFrameDurations.data(), sampleCount};
    const std::span<const std::uint64_t> sortedMallocSpan{sortedMallocCounts.data(), sampleCount};
    snapshotOut.fiftiethPercentileFrameTimeMilliseconds = evaluateNearestRankPercentileSorted(sortedDurationSpan, 0.50);
    snapshotOut.ninetyFifthPercentileFrameTimeMilliseconds =
        evaluateNearestRankPercentileSorted(sortedDurationSpan, 0.95);
    snapshotOut.ninetyNinthPercentileFrameTimeMilliseconds =
        evaluateNearestRankPercentileSorted(sortedDurationSpan, 0.99);
    snapshotOut.rollingNinetyNinthPercentileMallocCount = evaluateNearestRankPercentileSorted(sortedMallocSpan, 0.99);
}

} // namespace derivean::engine::frameProfiler
