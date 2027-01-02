#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "frame-profiler/constant/FrameProfilerConstants.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::frameProfiler {

// Single lock-free open-addressed accumulator entry (32 bytes). Once zoneIdentifier transitions from 0 through
// frameProfilerInitializingZoneSentinel to a compile-time StringIdentifier, displayNamePointer and displayNameLength
// are immutable compile-time string literals safe for concurrent lock-free reads during endFrame().
struct AtomicZoneBucket {
    std::atomic<std::uint64_t> zoneIdentifier{0U};
    std::atomic<const char*> displayNamePointer{nullptr};
    std::atomic<std::uint64_t> totalDurationNanoseconds{0U};
    std::atomic<std::uint32_t> displayNameLength{0U};
    std::atomic<std::uint32_t> callCount{0U};
};

// Per-thread lock-free zone accumulator slot isolated to Apple Silicon 128-byte cache-line granules (#833) so
// concurrent worker threads never incur cross-core false-sharing invalidations.
struct alignas(concurrency::cacheLineAlignmentBytes) FrameProfilerThreadSlot {
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<bool> hasActivity{false};
    std::atomic<std::uint32_t> overflowedZoneCount{0U};
    alignas(concurrency::cacheLineAlignmentBytes)
        std::array<AtomicZoneBucket, frameProfilerPerThreadBucketCapacity> buckets{};
};

static_assert(sizeof(AtomicZoneBucket) == 32U);
static_assert(alignof(FrameProfilerThreadSlot) == concurrency::cacheLineAlignmentBytes);
static_assert((sizeof(FrameProfilerThreadSlot) % concurrency::cacheLineAlignmentBytes) == 0U);
static_assert(std::atomic<std::uint64_t>::is_always_lock_free);
static_assert(std::atomic<const char*>::is_always_lock_free);
static_assert(std::atomic<std::uint32_t>::is_always_lock_free);

} // namespace derivean::engine::frameProfiler
