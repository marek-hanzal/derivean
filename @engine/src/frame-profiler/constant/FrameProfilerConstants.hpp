#pragma once

#include <cstddef>
#include <cstdint>

// Compile-time feature switch for the zero-overhead built-in scoped frame profiler (#840).
// Defaults to enabled (1) for development, profiling, and test builds; set DERIVEAN_ENABLE_FRAME_PROFILER=0
// (or build with --frame_profiler=n / DERIVEAN_SHIPPING_RELEASE) so DERIVEAN_PROFILE_SCOPE and
// ScopedFrameProfilerZone compile to exact zero instructions, zero stack bytes, and zero data symbols.
#if !defined(DERIVEAN_ENABLE_FRAME_PROFILER)
#if defined(DERIVEAN_SHIPPING_RELEASE)
#define DERIVEAN_ENABLE_FRAME_PROFILER 0
#else
#define DERIVEAN_ENABLE_FRAME_PROFILER 1
#endif
#endif

// Detect active AddressSanitizer / ThreadSanitizer instrumentation so global operator new interception never
// conflicts with sanitizer runtime allocators.
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
#define DERIVEAN_FRAME_PROFILER_SANITIZER_ACTIVE 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer)
#define DERIVEAN_FRAME_PROFILER_SANITIZER_ACTIVE 1
#else
#define DERIVEAN_FRAME_PROFILER_SANITIZER_ACTIVE 0
#endif
#else
#define DERIVEAN_FRAME_PROFILER_SANITIZER_ACTIVE 0
#endif

namespace derivean::engine::frameProfiler {

inline constexpr bool frameProfilerCompileTimeEnabled = (DERIVEAN_ENABLE_FRAME_PROFILER != 0);

// Power-of-two rolling window capacities for exact zero-allocation percentile calculation.
inline constexpr std::size_t frameProfilerHistoryCapacity = 128U;
inline constexpr std::size_t frameProfilerZoneHistoryCapacity = 64U;

// Lock-free per-thread zone accumulator table dimensions (zero heap allocations on hot paths).
inline constexpr std::size_t frameProfilerMaximumThreadSlots = 32U;
inline constexpr std::size_t frameProfilerPerThreadBucketCapacity = 64U;
inline constexpr std::size_t frameProfilerMaximumTrackedZones = 64U;
inline constexpr std::size_t frameProfilerTopZoneReportCapacity = 8U;

// Number of 128-byte cache-line-isolated stripes for lock-free global allocation counting.
inline constexpr std::size_t frameProfilerAllocationStripeCount = 16U;

// Sentinel identifier used during lock-free first-touch bucket publication (never equal to a normalized zone key).
inline constexpr std::uint64_t frameProfilerInitializingZoneSentinel = ~std::uint64_t{0U};
inline constexpr std::uint64_t frameProfilerReservedSentinelFallback = ~std::uint64_t{0U} - 1U;

inline constexpr double nanosecondsPerMillisecond = 1.0e6;
inline constexpr double millisecondsPerNanosecond = 1.0e-6;

static_assert((frameProfilerHistoryCapacity & (frameProfilerHistoryCapacity - 1U)) == 0U);
static_assert((frameProfilerZoneHistoryCapacity & (frameProfilerZoneHistoryCapacity - 1U)) == 0U);
static_assert((frameProfilerMaximumThreadSlots & (frameProfilerMaximumThreadSlots - 1U)) == 0U);
static_assert((frameProfilerPerThreadBucketCapacity & (frameProfilerPerThreadBucketCapacity - 1U)) == 0U);
static_assert((frameProfilerAllocationStripeCount & (frameProfilerAllocationStripeCount - 1U)) == 0U);

} // namespace derivean::engine::frameProfiler
