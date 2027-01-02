#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/schema/FrameProfilerThreadSlot.hpp"
#include "frame-profiler/schema/FrameProfilerZoneDescriptor.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::frameProfiler {

[[nodiscard]] inline std::size_t resolveCurrentThreadProfilerSlotIndex() noexcept {
    static std::atomic<std::uint32_t> nextThreadOrdinal{0U};
    thread_local const std::uint32_t threadSlotIndex = nextThreadOrdinal.fetch_add(1U, std::memory_order_relaxed) &
                                                       static_cast<std::uint32_t>(frameProfilerMaximumThreadSlots - 1U);
    return static_cast<std::size_t>(threadSlotIndex);
}

inline void recordCpuZoneIntoThreadSlot(FrameProfilerThreadSlot& slot, FrameProfilerZoneDescriptor descriptor,
                                        std::uint64_t durationNanoseconds) noexcept {
    const std::size_t bucketMask = frameProfilerPerThreadBucketCapacity - 1U;
    const std::size_t startBucketIndex =
        static_cast<std::size_t>(stringIdentifier::mixStringIdentifierBucketHash(descriptor.identifier.value)) &
        bucketMask;
    for (std::size_t probeOffset = 0U; probeOffset < frameProfilerPerThreadBucketCapacity; ++probeOffset) {
        AtomicZoneBucket& bucket = slot.buckets[(startBucketIndex + probeOffset) & bucketMask];
        const std::uint64_t existingIdentifier = bucket.zoneIdentifier.load(std::memory_order_relaxed);
        if (existingIdentifier == descriptor.identifier.value) {
            bucket.totalDurationNanoseconds.fetch_add(durationNanoseconds, std::memory_order_relaxed);
            bucket.callCount.fetch_add(1U, std::memory_order_relaxed);
            slot.hasActivity.store(true, std::memory_order_release);
            return;
        }
        if (existingIdentifier == 0U) {
            std::uint64_t expectedEmpty = 0U;
            if (bucket.zoneIdentifier.compare_exchange_strong(expectedEmpty, frameProfilerInitializingZoneSentinel,
                                                              std::memory_order_acq_rel, std::memory_order_acquire)) {
                const char* const namePointer =
                    descriptor.displayName.empty() ? nullptr : &descriptor.displayName.front();
                bucket.displayNamePointer.store(namePointer, std::memory_order_relaxed);
                bucket.displayNameLength.store(static_cast<std::uint32_t>(descriptor.displayName.size()),
                                               std::memory_order_relaxed);
                bucket.zoneIdentifier.store(descriptor.identifier.value, std::memory_order_release);
                bucket.totalDurationNanoseconds.fetch_add(durationNanoseconds, std::memory_order_relaxed);
                bucket.callCount.fetch_add(1U, std::memory_order_relaxed);
                slot.hasActivity.store(true, std::memory_order_release);
                return;
            }
            while (expectedEmpty == frameProfilerInitializingZoneSentinel) {
                expectedEmpty = bucket.zoneIdentifier.load(std::memory_order_acquire);
            }
            if (expectedEmpty == descriptor.identifier.value) {
                bucket.totalDurationNanoseconds.fetch_add(durationNanoseconds, std::memory_order_relaxed);
                bucket.callCount.fetch_add(1U, std::memory_order_relaxed);
                slot.hasActivity.store(true, std::memory_order_release);
                return;
            }
        }
    }
    slot.overflowedZoneCount.fetch_add(1U, std::memory_order_relaxed);
}

inline void resetThreadAccumulatorSlots(
    std::array<FrameProfilerThreadSlot, frameProfilerMaximumThreadSlots>& threadSlots) noexcept {
    for (FrameProfilerThreadSlot& slot : threadSlots) {
        slot.hasActivity.store(false, std::memory_order_relaxed);
        slot.overflowedZoneCount.store(0U, std::memory_order_relaxed);
        for (AtomicZoneBucket& bucket : slot.buckets) {
            bucket.zoneIdentifier.store(0U, std::memory_order_relaxed);
            bucket.displayNamePointer.store(nullptr, std::memory_order_relaxed);
            bucket.displayNameLength.store(0U, std::memory_order_relaxed);
            bucket.totalDurationNanoseconds.store(0U, std::memory_order_relaxed);
            bucket.callCount.store(0U, std::memory_order_relaxed);
        }
    }
}

inline void discardPendingThreadSlotActivity(
    std::array<FrameProfilerThreadSlot, frameProfilerMaximumThreadSlots>& threadSlots) noexcept {
    for (FrameProfilerThreadSlot& slot : threadSlots) {
        if (!slot.hasActivity.exchange(false, std::memory_order_acq_rel)) {
            continue;
        }
        for (AtomicZoneBucket& bucket : slot.buckets) {
            const std::uint64_t identifier = bucket.zoneIdentifier.load(std::memory_order_acquire);
            if (identifier == 0U || identifier == frameProfilerInitializingZoneSentinel) {
                continue;
            }
            static_cast<void>(bucket.totalDurationNanoseconds.exchange(0U, std::memory_order_relaxed));
            static_cast<void>(bucket.callCount.exchange(0U, std::memory_order_relaxed));
        }
    }
}

} // namespace derivean::engine::frameProfiler
