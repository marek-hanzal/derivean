#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::concurrency {

// Isolates a per-worker slot or accumulator onto its own 128-byte Apple Silicon cache line so adjacent elements in
// contiguous arrays or vectors never incur cross-core false-sharing invalidations.
template <typename ValueType> struct alignas(cacheLineAlignmentBytes) CacheLineAlignedSlot {
    ValueType value{};
};

// Standalone 128-byte-isolated atomic counter preventing cache-line bouncing against neighboring counters or locks.
struct alignas(cacheLineAlignmentBytes) CacheLineAlignedAtomicCounter {
    std::atomic<std::uint64_t> value{0U};
};

static_assert(alignof(CacheLineAlignedAtomicCounter) == cacheLineAlignmentBytes);
static_assert(sizeof(CacheLineAlignedAtomicCounter) == cacheLineAlignmentBytes);
static_assert(std::atomic<std::uint64_t>::is_always_lock_free);

} // namespace derivean::engine::concurrency
