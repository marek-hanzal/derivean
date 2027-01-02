#pragma once

#include <cstddef>

namespace derivean::engine::concurrency {

// Apple Silicon M1-M4 L1/L2 coherence granule is 128 bytes (Apple Silicon CPU Optimization Guide, docs/credits.md).
// Aligning contended cross-thread slots to 128 bytes eliminates false sharing on arm64 (128 B) and x86-64 (64 B,
// an exact divisor of 128 B) with one portable compile-time constant.
inline constexpr std::size_t cacheLineAlignmentBytes = 128U;

inline constexpr std::size_t minimumRingBufferCapacity = 2U;
inline constexpr std::size_t defaultStripedCounterStripeCount = 16U;

static_assert((cacheLineAlignmentBytes & (cacheLineAlignmentBytes - 1U)) == 0U);
static_assert(cacheLineAlignmentBytes >= 128U);
static_assert((defaultStripedCounterStripeCount & (defaultStripedCounterStripeCount - 1U)) == 0U);

} // namespace derivean::engine::concurrency
