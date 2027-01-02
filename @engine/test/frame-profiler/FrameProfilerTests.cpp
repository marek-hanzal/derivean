// Cohesive built-in frame profiler CPU contract suite (339 lines): compile-time StringIdentifier descriptors, 128-byte
// slot alignment, exact p50/p95/p99 and ring wraparound, top-N CPU/GPU sorting, zero-allocation steady-state hot path,
// mallocCountPerFrame tracking, multi-threaded lock-free worker recording, WorkQueue utilization, and ns/scope
// overhead.
#include "frame-profiler/FrameProfilerTests.hpp"

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/schema/FrameProfilerThreadSlot.hpp"
#include "frame-profiler/service/FrameAllocationTracker.hpp"
#include "frame-profiler/service/FrameProfiler.hpp"
#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <string_view>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::frameProfiler;

[[nodiscard]] bool verifyCompileTimeDescriptorsAndAlignment() {
    static_assert(frameProfilerCompileTimeEnabled, "Engine test suite expects DERIVEAN_ENABLE_FRAME_PROFILER=1");
    static_assert(alignof(FrameProfilerThreadSlot) == concurrency::cacheLineAlignmentBytes);
    static_assert((sizeof(FrameProfilerThreadSlot) % concurrency::cacheLineAlignmentBytes) == 0U);
    static_assert(sizeof(AtomicZoneBucket) == 32U);

    constexpr FrameProfilerZoneDescriptor descriptor = makeCompileTimeZoneDescriptor("VisibilityAndTerrainRender");
    constexpr stringIdentifier::StringIdentifier expectedIdentifier =
        stringIdentifier::makeCompileTimeStringIdentifier("VisibilityAndTerrainRender");
    static_assert(descriptor.identifier == expectedIdentifier);
    static_assert(descriptor.displayName == "VisibilityAndTerrainRender");
    static_assert(descriptor.domain == FrameProfilerZoneDomain::Cpu);

    constexpr FrameProfilerZoneDescriptor gpuDescriptor =
        makeCompileTimeZoneDescriptor("GpuVirtualShadowMaps", FrameProfilerZoneDomain::Gpu);
    static_assert(gpuDescriptor.domain == FrameProfilerZoneDomain::Gpu);
    static_assert(gpuDescriptor.identifier != descriptor.identifier);
    return true;
}

[[nodiscard]] bool verifyPercentilesWraparoundAndTopZoneSorting() {
    FrameProfilerSession session;
    session.reset();
    session.setWorkQueueThreadCapacity(4U);

    constexpr auto cpuZoneFast = makeCompileTimeZoneDescriptor("CpuFastZone");
    constexpr auto cpuZoneMedium = makeCompileTimeZoneDescriptor("CpuMediumZone");
    constexpr auto cpuZoneSlow = makeCompileTimeZoneDescriptor("CpuSlowZone");
    constexpr auto gpuZonePrimary = makeCompileTimeZoneDescriptor("GpuPrimaryPass", FrameProfilerZoneDomain::Gpu);
    constexpr auto gpuZoneSecondary = makeCompileTimeZoneDescriptor("GpuSecondaryPass", FrameProfilerZoneDomain::Gpu);

    // 100 synthetic frames: 95 @ 10 ms, 4 @ 20 ms, 1 @ 50 ms -> p50 = 10.0, p95 = 10.0, p99 = 20.0.
    std::uint64_t syntheticClock = 1'000'000'000ULL;
    for (std::uint32_t frameIndex = 0U; frameIndex < 100U; ++frameIndex) {
        const std::uint64_t frameDurationNanoseconds =
            (frameIndex == 99U) ? 50'000'000ULL : (frameIndex >= 95U ? 20'000'000ULL : 10'000'000ULL);
        session.beginFrame(syntheticClock);
        session.recordCpuZoneDurationNanoseconds(cpuZoneFast, 500'000ULL);
        session.recordCpuZoneDurationNanoseconds(cpuZoneMedium, 2'000'000ULL);
        session.recordCpuZoneDurationNanoseconds(cpuZoneSlow, 6'000'000ULL);
        session.recordGpuZoneDurationMilliseconds(gpuZoneSecondary, 1.25);
        session.recordGpuZoneDurationMilliseconds(gpuZonePrimary, 3.75);
        syntheticClock += frameDurationNanoseconds;
        session.endFrame(syntheticClock);
    }

    const FrameProfilerSnapshot snapshot = session.latestSnapshot();
    if (snapshot.frameSequenceNumber != 100U || snapshot.rollingFrameSampleCount != 100U ||
        std::abs(snapshot.fiftiethPercentileFrameTimeMilliseconds - 10.0) > 1.0e-6 ||
        std::abs(snapshot.ninetyFifthPercentileFrameTimeMilliseconds - 10.0) > 1.0e-6 ||
        std::abs(snapshot.ninetyNinthPercentileFrameTimeMilliseconds - 20.0) > 1.0e-6) {
        std::fprintf(stderr, "[frame-profiler-test] Percentile mismatch: n=%u p50=%.3f p95=%.3f p99=%.3f\n",
                     snapshot.rollingFrameSampleCount, snapshot.fiftiethPercentileFrameTimeMilliseconds,
                     snapshot.ninetyFifthPercentileFrameTimeMilliseconds,
                     snapshot.ninetyNinthPercentileFrameTimeMilliseconds);
        return false;
    }
    if (snapshot.topCpuZoneCount != 3U || snapshot.topCpuZones[0].zoneName != "CpuSlowZone" ||
        snapshot.topCpuZones[1].zoneName != "CpuMediumZone" || snapshot.topCpuZones[2].zoneName != "CpuFastZone" ||
        std::abs(snapshot.topCpuZones[0].ninetyNinthPercentileMilliseconds - 6.0) > 1.0e-6) {
        std::fprintf(stderr, "[frame-profiler-test] Top CPU zone sorting mismatch.\n");
        return false;
    }
    if (snapshot.topGpuZoneCount != 2U || snapshot.topGpuZones[0].zoneName != "GpuPrimaryPass" ||
        snapshot.topGpuZones[1].zoneName != "GpuSecondaryPass" ||
        std::abs(snapshot.topGpuZones[0].lastFrameMilliseconds - 3.75) > 1.0e-3) {
        std::fprintf(stderr, "[frame-profiler-test] Top GPU zone sorting mismatch.\n");
        return false;
    }

    // Ring wraparound: 128 new frames at 8.0 ms must evict the earlier 50 ms and 20 ms spikes completely.
    for (std::uint32_t frameIndex = 0U; frameIndex < frameProfilerHistoryCapacity; ++frameIndex) {
        session.beginFrame(syntheticClock);
        syntheticClock += 8'000'000ULL;
        session.endFrame(syntheticClock);
    }
    const FrameProfilerSnapshot wrapped = session.latestSnapshot();
    if (wrapped.rollingFrameSampleCount != frameProfilerHistoryCapacity ||
        std::abs(wrapped.ninetyNinthPercentileFrameTimeMilliseconds - 8.0) > 1.0e-6 ||
        std::abs(wrapped.fiftiethPercentileFrameTimeMilliseconds - 8.0) > 1.0e-6) {
        std::fprintf(stderr, "[frame-profiler-test] Ring wraparound mismatch: n=%u p50=%.3f p99=%.3f\n",
                     wrapped.rollingFrameSampleCount, wrapped.fiftiethPercentileFrameTimeMilliseconds,
                     wrapped.ninetyNinthPercentileFrameTimeMilliseconds);
        return false;
    }

    // Stale pre-frame zones recorded while no frame is active must be discarded on beginFrame().
    constexpr auto staleZone = makeCompileTimeZoneDescriptor("StalePreFrameZone");
    session.recordCpuZoneDurationNanoseconds(staleZone, 900'000'000ULL);
    session.beginFrame(syntheticClock);
    syntheticClock += 5'000'000ULL;
    session.endFrame(syntheticClock);
    const FrameProfilerSnapshot afterStaleSnapshot = session.latestSnapshot();
    for (std::uint32_t zoneIndex = 0U; zoneIndex < afterStaleSnapshot.topCpuZoneCount; ++zoneIndex) {
        if (afterStaleSnapshot.topCpuZones[zoneIndex].zoneName == "StalePreFrameZone") {
            std::fprintf(stderr, "[frame-profiler-test] Stale pre-frame zone leaked into next frame.\n");
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyZeroAllocationsAndMallocCounting() {
    resetGlobalFrameProfiler();

    // Warmup frame to bind main-thread slot ordinal and initialize first-touch zone buckets.
    {
        ScopedProfilerFrame warmupFrame;
        DERIVEAN_PROFILE_SCOPE("SteadyStateZoneAlpha");
        DERIVEAN_PROFILE_SCOPE("SteadyStateZoneBeta");
        DERIVEAN_PROFILE_GPU_ZONE("SteadyStateGpuZone", 0.75);
    }

    for (int frameIndex = 0; frameIndex < 10; ++frameIndex) {
        {
            ScopedProfilerFrame steadyFrame;
            for (int callIndex = 0; callIndex < 16; ++callIndex) {
                DERIVEAN_PROFILE_SCOPE("SteadyStateZoneAlpha");
                DERIVEAN_PROFILE_SCOPE("SteadyStateZoneBeta");
            }
            DERIVEAN_PROFILE_GPU_ZONE("SteadyStateGpuZone", 0.75);
        }
        const FrameProfilerSnapshot steadySnapshot = latestFrameProfilerSnapshot();
        if (steadySnapshot.mallocCountPerFrame != 0U || steadySnapshot.operatorNewCountPerFrame != 0U ||
            steadySnapshot.allocatedBytesPerFrame != 0U) {
            std::fprintf(stderr,
                         "[frame-profiler-test] Steady-state profiler frame allocated memory: malloc=%llu new=%llu "
                         "bytes=%llu\n",
                         static_cast<unsigned long long>(steadySnapshot.mallocCountPerFrame),
                         static_cast<unsigned long long>(steadySnapshot.operatorNewCountPerFrame),
                         static_cast<unsigned long long>(steadySnapshot.allocatedBytesPerFrame));
            return false;
        }
    }

    // Verify intentional heap allocations and external SDL allocations are counted accurately.
    // Retain pointers past frame exit to prevent compiler N3664 heap-to-stack allocation elision under -O2.
    std::vector<std::unique_ptr<std::array<std::uint8_t, 256U>>> retainedBlocks;
    retainedBlocks.reserve(5U);
    {
        ScopedProfilerFrame allocatingFrame;
        for (int allocationIndex = 0; allocationIndex < 5; ++allocationIndex) {
            auto block = std::make_unique<std::array<std::uint8_t, 256U>>();
            (*block)[0] = static_cast<std::uint8_t>(allocationIndex + 1);
            retainedBlocks.push_back(std::move(block));
        }
        recordExternalHeapAllocation(128U);
        recordExternalHeapAllocation(256U);
    }
    if (retainedBlocks.size() != 5U || (*retainedBlocks[4])[0] != 5U) {
        return false;
    }

    const FrameProfilerSnapshot allocatingSnapshot = latestFrameProfilerSnapshot();
    if (isOperatorNewInterceptionActive()) {
        if (allocatingSnapshot.operatorNewCountPerFrame < 5U ||
            allocatingSnapshot.externalAllocationCountPerFrame != 2U || allocatingSnapshot.mallocCountPerFrame < 7U ||
            allocatingSnapshot.allocatedBytesPerFrame < (5U * 256U + 384U)) {
            std::fprintf(stderr,
                         "[frame-profiler-test] Heap allocation counting mismatch: new=%llu ext=%llu total=%llu "
                         "bytes=%llu\n",
                         static_cast<unsigned long long>(allocatingSnapshot.operatorNewCountPerFrame),
                         static_cast<unsigned long long>(allocatingSnapshot.externalAllocationCountPerFrame),
                         static_cast<unsigned long long>(allocatingSnapshot.mallocCountPerFrame),
                         static_cast<unsigned long long>(allocatingSnapshot.allocatedBytesPerFrame));
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyMultiThreadedZonesAndWorkQueueUtilization() {
    resetGlobalFrameProfiler();

    constexpr std::uint32_t workerCount = 8U;
    constexpr std::uint32_t scopesPerWorker = 1000U;
    {
        ScopedProfilerFrame threadedFrame;
        std::vector<std::jthread> workers;
        workers.reserve(workerCount);
        for (std::uint32_t workerIndex = 0U; workerIndex < workerCount; ++workerIndex) {
            workers.emplace_back([] {
                for (std::uint32_t scopeIndex = 0U; scopeIndex < scopesPerWorker; ++scopeIndex) {
                    DERIVEAN_PROFILE_SCOPE("MultiThreadedWorkerZone");
                }
            });
        }
    }

    const FrameProfilerSnapshot threadedSnapshot = latestFrameProfilerSnapshot();
    bool foundWorkerZone = false;
    for (std::uint32_t zoneIndex = 0U; zoneIndex < threadedSnapshot.topCpuZoneCount; ++zoneIndex) {
        if (threadedSnapshot.topCpuZones[zoneIndex].zoneName == "MultiThreadedWorkerZone") {
            foundWorkerZone = true;
            if (threadedSnapshot.topCpuZones[zoneIndex].lastFrameCallCount != workerCount * scopesPerWorker) {
                std::fprintf(stderr, "[frame-profiler-test] Worker zone call count mismatch: got=%u expected=%u\n",
                             threadedSnapshot.topCpuZones[zoneIndex].lastFrameCallCount, workerCount * scopesPerWorker);
                return false;
            }
        }
    }
    if (!foundWorkerZone || threadedSnapshot.overflowedZoneCount != 0U) {
        std::fprintf(stderr, "[frame-profiler-test] Multi-threaded worker zone missing or overflowed (%u).\n",
                     threadedSnapshot.overflowedZoneCount);
        return false;
    }

    // Deterministic synthetic WorkQueue utilization checks: idle (0%), completed batch (50%), in-flight (50%).
    FrameProfilerSession utilizationSession;
    utilizationSession.reset();
    utilizationSession.setWorkQueueThreadCapacity(4U);

    utilizationSession.beginFrame(10'000'000ULL);
    utilizationSession.endFrame(20'000'000ULL);
    if (std::abs(utilizationSession.latestSnapshot().workQueueUtilization) > 1.0e-9) {
        std::fprintf(stderr, "[frame-profiler-test] Idle WorkQueue utilization expected 0.0, got %.4f\n",
                     utilizationSession.latestSnapshot().workQueueUtilization);
        return false;
    }

    utilizationSession.beginFrame(20'000'000ULL);
    utilizationSession.beginWorkQueueActivity(4U);
    utilizationSession.endWorkQueueActivity(4U, 5'000'000ULL);
    utilizationSession.endFrame(30'000'000ULL);
    const FrameProfilerSnapshot halfBusySnapshot = utilizationSession.latestSnapshot();
    if (std::abs(halfBusySnapshot.workQueueUtilization - 0.5) > 1.0e-6 ||
        halfBusySnapshot.workQueueCompletedBatchCount != 1U ||
        std::abs(halfBusySnapshot.workQueueActiveWorkerMilliseconds - 20.0) > 1.0e-6) {
        std::fprintf(stderr,
                     "[frame-profiler-test] Completed batch WorkQueue utilization mismatch: util=%.4f batches=%u "
                     "workerMs=%.3f\n",
                     halfBusySnapshot.workQueueUtilization, halfBusySnapshot.workQueueCompletedBatchCount,
                     halfBusySnapshot.workQueueActiveWorkerMilliseconds);
        return false;
    }

    utilizationSession.beginFrame(30'000'000ULL);
    utilizationSession.beginWorkQueueActivity(2U);
    utilizationSession.endFrame(40'000'000ULL);
    const FrameProfilerSnapshot inFlightSnapshot = utilizationSession.latestSnapshot();
    utilizationSession.endWorkQueueActivity(2U, 1'000'000ULL);
    if (inFlightSnapshot.workQueueInFlightThreadCount != 2U ||
        std::abs(inFlightSnapshot.workQueueUtilization - 0.5) > 1.0e-6) {
        std::fprintf(stderr, "[frame-profiler-test] In-flight WorkQueue utilization mismatch: threads=%u util=%.4f\n",
                     inFlightSnapshot.workQueueInFlightThreadCount, inFlightSnapshot.workQueueUtilization);
        return false;
    }

    // Verify SharedUtilityWorkQueueLease automatically reports non-zero WorkQueue activity into global profiler.
    resetGlobalFrameProfiler();
    {
        ScopedProfilerFrame leaseFrame;
        const auto utilityLease = workerPool::tryAcquireSharedUtilityWorkQueueLease();
        if (utilityLease.workQueue() != nullptr) {
            std::atomic<std::uint64_t> checksum{0U};
            utilityLease.workQueue()->runBatch(64U, [&](std::size_t itemIndex) {
                checksum.fetch_add(static_cast<std::uint64_t>(itemIndex) + 1ULL, std::memory_order_relaxed);
            });
        }
    }
    const FrameProfilerSnapshot leaseSnapshot = latestFrameProfilerSnapshot();
    if (leaseSnapshot.workQueueCompletedBatchCount == 0U || leaseSnapshot.workQueueUtilization <= 0.0) {
        std::fprintf(stderr,
                     "[frame-profiler-test] SharedUtilityWorkQueueLease telemetry missing: batches=%u util=%.4f\n",
                     leaseSnapshot.workQueueCompletedBatchCount, leaseSnapshot.workQueueUtilization);
        return false;
    }
    return true;
}

[[nodiscard]] bool measureScopeOverheadAndVerifyZeroAllocations() {
    resetGlobalFrameProfiler();
    constexpr std::uint32_t measuredIterations = 100'000U;
    {
        ScopedProfilerFrame warmupFrame;
        DERIVEAN_PROFILE_SCOPE("OverheadMeasurementProbe");
    }

    const std::uint64_t startedNanoseconds = readProfilerClockNanoseconds();
    {
        ScopedProfilerFrame measuredFrame;
        for (std::uint32_t iterationIndex = 0U; iterationIndex < measuredIterations; ++iterationIndex) {
            DERIVEAN_PROFILE_SCOPE("OverheadMeasurementProbe");
        }
    }
    const std::uint64_t finishedNanoseconds = readProfilerClockNanoseconds();
    const double nanosecondsPerScope =
        static_cast<double>(finishedNanoseconds - startedNanoseconds) / static_cast<double>(measuredIterations);
    const FrameProfilerSnapshot measuredSnapshot = latestFrameProfilerSnapshot();
    std::printf("[frame-profiler-test] Measured overhead: %.1f ns/scope (%u calls, mallocCountPerFrame=%llu)\n",
                nanosecondsPerScope, measuredIterations,
                static_cast<unsigned long long>(measuredSnapshot.mallocCountPerFrame));
    return measuredSnapshot.mallocCountPerFrame == 0U && nanosecondsPerScope < 1000.0;
}

} // namespace

bool checkFrameProfiler() {
    const bool descriptorsPassed = verifyCompileTimeDescriptorsAndAlignment();
    const bool percentilesPassed = verifyPercentilesWraparoundAndTopZoneSorting();
    const bool allocationsPassed = verifyZeroAllocationsAndMallocCounting();
    const bool concurrencyPassed = verifyMultiThreadedZonesAndWorkQueueUtilization();
    const bool overheadPassed = measureScopeOverheadAndVerifyZeroAllocations();
    return descriptorsPassed && percentilesPassed && allocationsPassed && concurrencyPassed && overheadPassed;
}

} // namespace derivean::engine::test
