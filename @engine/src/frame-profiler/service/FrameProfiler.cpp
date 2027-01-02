// Cohesive FrameProfilerSession lifecycle and snapshot publication unit (254 lines).
#include "frame-profiler/service/FrameProfiler.hpp"

#if DERIVEAN_ENABLE_FRAME_PROFILER

#include "frame-profiler/fn/FrameProfilerAggregation.hpp"
#include "frame-profiler/fn/FrameProfilerStatistics.hpp"
#include "frame-profiler/fn/FrameProfilerThreadSlotOperations.hpp"
#include "frame-profiler/service/FrameAllocationTracker.hpp"
#include "worker-pool/fn/WorkerPoolBudget.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <new>
#include <span>

namespace derivean::engine::frameProfiler {
namespace {

[[nodiscard]] std::uint32_t defaultEngineWorkQueueThreadCapacity() noexcept {
    const std::size_t performanceThreads = workerPool::computeSharedPerformanceWorkQueueThreadCount();
    const std::size_t utilityThreads = workerPool::computeSharedUtilityWorkQueueThreadCount();
    const std::size_t maximumPoolThreads = std::max(performanceThreads, utilityThreads);
    return static_cast<std::uint32_t>(std::max<std::size_t>(1U, maximumPoolThreads));
}

} // namespace

std::uint64_t readProfilerClockNanoseconds() noexcept {
    const auto elapsed = std::chrono::steady_clock::now().time_since_epoch();
    return static_cast<std::uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count());
}

void FrameProfilerSession::reset() noexcept {
    if (activeFrameDepth_ > 0U) {
        endAllocationTrackingScope();
    }
    activeFrameDepth_ = 0U;
    frameStartNanoseconds_ = 0U;
    frameStartAllocations_ = {};
    frameStartWorkQueueNanoseconds_ = 0U;
    frameStartWorkQueueBatches_ = 0U;
    frameSequenceNumber_ = 0U;
    frameHistoryWriteIndex_ = 0U;
    frameHistorySampleCount_ = 0U;
    frameDurationHistoryMilliseconds_.fill(0.0);
    frameMallocCountHistory_.fill(0U);
    gpuZoneScratchCount_ = 0U;
    trackedZoneCount_ = 0U;
    overflowedTrackedZoneCount_ = 0U;
    resetThreadAccumulatorSlots(threadSlots_);
    workQueueActiveWorkerNanoseconds_.reset();
    workQueueCompletedBatchCount_.reset();
    workQueueInFlightThreadCount_.store(0U, std::memory_order_relaxed);
    workQueueThreadCapacity_.store(defaultEngineWorkQueueThreadCapacity(), std::memory_order_relaxed);
    const std::lock_guard lock{snapshotMutex_};
    publishedSnapshot_ = FrameProfilerSnapshot{
        .compileTimeEnabled = true,
        .workQueueThreadCapacity = workQueueThreadCapacity_.load(std::memory_order_relaxed),
    };
}

void FrameProfilerSession::beginFrame(std::uint64_t timestampNanoseconds) noexcept {
    if (activeFrameDepth_ > 0U) {
        ++activeFrameDepth_;
        return;
    }
    activeFrameDepth_ = 1U;
    gpuZoneScratchCount_ = 0U;
    discardPendingThreadSlotActivity(threadSlots_);
    frameStartNanoseconds_ = timestampNanoseconds != 0U ? timestampNanoseconds : readProfilerClockNanoseconds();
    beginAllocationTrackingScope();
    frameStartAllocations_ = readCumulativeHeapAllocationCounters();
    frameStartWorkQueueNanoseconds_ = workQueueActiveWorkerNanoseconds_.loadSum();
    frameStartWorkQueueBatches_ = workQueueCompletedBatchCount_.loadSum();
}

void FrameProfilerSession::cancelFrame() noexcept {
    if (activeFrameDepth_ == 0U) {
        return;
    }
    --activeFrameDepth_;
    if (activeFrameDepth_ > 0U) {
        return;
    }
    endAllocationTrackingScope();
    gpuZoneScratchCount_ = 0U;
    discardPendingThreadSlotActivity(threadSlots_);
}

void FrameProfilerSession::recordCpuZoneDurationNanoseconds(FrameProfilerZoneDescriptor descriptor,
                                                            std::uint64_t durationNanoseconds) noexcept {
    if (descriptor.identifier.isEmpty()) {
        return;
    }
    recordCpuZoneIntoThreadSlot(threadSlots_[resolveCurrentThreadProfilerSlotIndex()], descriptor, durationNanoseconds);
}

void FrameProfilerSession::recordGpuZoneDurationMilliseconds(FrameProfilerZoneDescriptor descriptor,
                                                             double durationMilliseconds) noexcept {
    if (descriptor.identifier.isEmpty()) {
        return;
    }
    const double sanitizedMilliseconds = sanitizeNonNegativeMilliseconds(durationMilliseconds);
    const auto durationNanoseconds =
        static_cast<std::uint64_t>(std::llround(sanitizedMilliseconds * nanosecondsPerMillisecond));
    for (std::uint32_t index = 0U; index < gpuZoneScratchCount_; ++index) {
        if (gpuZoneScratch_[index].zoneIdentifier == descriptor.identifier) {
            gpuZoneScratch_[index].totalNanoseconds += durationNanoseconds;
            ++gpuZoneScratch_[index].callCount;
            return;
        }
    }
    if (gpuZoneScratchCount_ < frameProfilerMaximumTrackedZones) {
        gpuZoneScratch_[gpuZoneScratchCount_++] = FrameProfilerZoneAccumulator{
            .zoneIdentifier = descriptor.identifier,
            .zoneName = descriptor.displayName,
            .domain = FrameProfilerZoneDomain::Gpu,
            .totalNanoseconds = durationNanoseconds,
            .callCount = 1U,
        };
    } else {
        ++overflowedTrackedZoneCount_;
    }
}

void FrameProfilerSession::setWorkQueueThreadCapacity(std::uint32_t workerThreadCapacity) noexcept {
    workQueueThreadCapacity_.store(std::max<std::uint32_t>(1U, workerThreadCapacity), std::memory_order_relaxed);
}

void FrameProfilerSession::beginWorkQueueActivity(std::uint32_t activeThreadCount) noexcept {
    workQueueInFlightThreadCount_.fetch_add(std::max<std::uint32_t>(1U, activeThreadCount), std::memory_order_relaxed);
}

void FrameProfilerSession::endWorkQueueActivity(std::uint32_t activeThreadCount,
                                                std::uint64_t elapsedNanoseconds) noexcept {
    const std::uint32_t effectiveThreads = std::max<std::uint32_t>(1U, activeThreadCount);
    std::uint32_t inFlight = workQueueInFlightThreadCount_.load(std::memory_order_relaxed);
    while (inFlight > 0U) {
        const std::uint32_t updated = inFlight >= effectiveThreads ? (inFlight - effectiveThreads) : 0U;
        if (workQueueInFlightThreadCount_.compare_exchange_weak(inFlight, updated, std::memory_order_relaxed,
                                                                std::memory_order_relaxed)) {
            break;
        }
    }
    workQueueActiveWorkerNanoseconds_.increment(elapsedNanoseconds * static_cast<std::uint64_t>(effectiveThreads));
    workQueueCompletedBatchCount_.increment(1U);
}

void FrameProfilerSession::endFrame(std::uint64_t timestampNanoseconds) noexcept {
    if (activeFrameDepth_ == 0U) {
        return;
    }
    --activeFrameDepth_;
    if (activeFrameDepth_ > 0U) {
        return;
    }

    const std::uint64_t frameEndNanoseconds =
        timestampNanoseconds != 0U ? timestampNanoseconds : readProfilerClockNanoseconds();
    const std::uint64_t frameDurationNanoseconds =
        frameEndNanoseconds >= frameStartNanoseconds_ ? (frameEndNanoseconds - frameStartNanoseconds_) : 0U;
    const double frameDurationMilliseconds = static_cast<double>(frameDurationNanoseconds) * millisecondsPerNanosecond;

    const FrameAllocationCounters frameEndAllocations = readCumulativeHeapAllocationCounters();
    endAllocationTrackingScope();
    const FrameAllocationCounters frameAllocationDelta = frameEndAllocations.deltaSince(frameStartAllocations_);

    const std::uint64_t endWorkQueueNanoseconds = workQueueActiveWorkerNanoseconds_.loadSum();
    const std::uint64_t endWorkQueueBatches = workQueueCompletedBatchCount_.loadSum();
    const std::uint64_t deltaWorkQueueNanoseconds = endWorkQueueNanoseconds >= frameStartWorkQueueNanoseconds_
                                                        ? (endWorkQueueNanoseconds - frameStartWorkQueueNanoseconds_)
                                                        : 0U;
    const std::uint64_t deltaWorkQueueBatches =
        endWorkQueueBatches >= frameStartWorkQueueBatches_ ? (endWorkQueueBatches - frameStartWorkQueueBatches_) : 0U;
    const std::uint32_t inFlightThreads = workQueueInFlightThreadCount_.load(std::memory_order_relaxed);
    const std::uint32_t threadCapacity =
        std::max<std::uint32_t>(1U, workQueueThreadCapacity_.load(std::memory_order_relaxed));

    for (std::uint32_t index = 0U; index < trackedZoneCount_; ++index) {
        trackedZones_[index].lastFrameMilliseconds = 0.0;
        trackedZones_[index].lastFrameCallCount = 0U;
    }

    std::uint32_t overflowedSlotsAndZones = overflowedTrackedZoneCount_;
    const double lastCpuZonesTotalMilliseconds = drainThreadSlotsIntoTrackedZones(
        threadSlots_, trackedZones_, trackedZoneCount_, overflowedTrackedZoneCount_, overflowedSlotsAndZones);
    const double lastGpuZonesTotalMilliseconds = mergeGpuAccumulatorsIntoTrackedZones(
        std::span<const FrameProfilerZoneAccumulator>{gpuZoneScratch_.data(), gpuZoneScratchCount_}, trackedZones_,
        trackedZoneCount_, overflowedTrackedZoneCount_);
    gpuZoneScratchCount_ = 0U;

    frameDurationHistoryMilliseconds_[frameHistoryWriteIndex_] = frameDurationMilliseconds;
    frameMallocCountHistory_[frameHistoryWriteIndex_] = frameAllocationDelta.totalAllocationCount();
    frameHistoryWriteIndex_ =
        (frameHistoryWriteIndex_ + 1U) & static_cast<std::uint32_t>(frameProfilerHistoryCapacity - 1U);
    if (frameHistorySampleCount_ < frameProfilerHistoryCapacity) {
        ++frameHistorySampleCount_;
    }
    ++frameSequenceNumber_;

    FrameProfilerSnapshot nextSnapshot{
        .compileTimeEnabled = true,
        .frameSequenceNumber = frameSequenceNumber_,
        .rollingFrameSampleCount = frameHistorySampleCount_,
        .lastFrameDurationMilliseconds = frameDurationMilliseconds,
        .lastCpuZonesTotalMilliseconds = lastCpuZonesTotalMilliseconds,
        .lastGpuZonesTotalMilliseconds = lastGpuZonesTotalMilliseconds,
        .mallocCountPerFrame = frameAllocationDelta.totalAllocationCount(),
        .operatorNewCountPerFrame = frameAllocationDelta.operatorNewAllocationCount,
        .externalAllocationCountPerFrame = frameAllocationDelta.externalAllocationCount,
        .allocatedBytesPerFrame = frameAllocationDelta.allocatedByteCount,
        .workQueueUtilization = computeWorkQueueUtilization(deltaWorkQueueNanoseconds, frameDurationNanoseconds,
                                                            threadCapacity, inFlightThreads),
        .workQueueActiveWorkerMilliseconds = static_cast<double>(deltaWorkQueueNanoseconds) * millisecondsPerNanosecond,
        .workQueueCompletedBatchCount = static_cast<std::uint32_t>(deltaWorkQueueBatches),
        .workQueueInFlightThreadCount = inFlightThreads,
        .workQueueThreadCapacity = threadCapacity,
        .overflowedZoneCount = overflowedSlotsAndZones,
    };
    populateFrameHistoryPercentiles(frameDurationHistoryMilliseconds_, frameMallocCountHistory_,
                                    frameHistorySampleCount_, nextSnapshot);
    populateTopZoneSummariesIntoSnapshot(
        std::span<FrameProfilerTrackedZoneState>{trackedZones_.data(), trackedZoneCount_}, nextSnapshot);

    const std::lock_guard lock{snapshotMutex_};
    publishedSnapshot_ = nextSnapshot;
}

FrameProfilerSnapshot FrameProfilerSession::latestSnapshot() const noexcept {
    const std::lock_guard lock{snapshotMutex_};
    return publishedSnapshot_;
}

bool FrameProfilerSession::isFrameActive() const noexcept {
    return activeFrameDepth_ > 0U;
}

FrameProfilerSession& globalFrameProfiler() noexcept {
    alignas(FrameProfilerSession) static std::byte immortalStorage[sizeof(FrameProfilerSession)];
    static FrameProfilerSession* const session = []() noexcept {
        FrameProfilerSession* const constructed = ::new (static_cast<void*>(immortalStorage)) FrameProfilerSession();
        constructed->setWorkQueueThreadCapacity(defaultEngineWorkQueueThreadCapacity());
        return constructed;
    }();
    return *session;
}

} // namespace derivean::engine::frameProfiler

#endif
