#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/schema/CacheLineAlignedSlot.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::concurrency {

// Lock-free 128-byte-padded thread-striped atomic counter eliminating cross-core cache-line bouncing on hot
// multi-threaded telemetry increments (Apple Silicon CPU Optimization Guide, docs/credits.md).
template <std::size_t StripeCount = defaultStripedCounterStripeCount>
class alignas(cacheLineAlignmentBytes) CacheLineStripedCounter final {
  public:
    static_assert(StripeCount > 0U && (StripeCount & (StripeCount - 1U)) == 0U,
                  "StripeCount must be a non-zero power of two");

    CacheLineStripedCounter() noexcept = default;

    CacheLineStripedCounter(const CacheLineStripedCounter&) = delete;
    CacheLineStripedCounter& operator=(const CacheLineStripedCounter&) = delete;
    CacheLineStripedCounter(CacheLineStripedCounter&&) = delete;
    CacheLineStripedCounter& operator=(CacheLineStripedCounter&&) = delete;

    void increment(std::uint64_t delta = 1U) const noexcept {
        stripes_[resolveCurrentThreadStripeIndex()].value.fetch_add(delta, std::memory_order_relaxed);
    }

    [[nodiscard]] std::uint64_t loadSum() const noexcept {
        std::uint64_t total = 0U;
        for (const CacheLineAlignedAtomicCounter& stripe : stripes_) {
            total += stripe.value.load(std::memory_order_relaxed);
        }
        return total;
    }

    void reset() noexcept {
        for (CacheLineAlignedAtomicCounter& stripe : stripes_) {
            stripe.value.store(0U, std::memory_order_relaxed);
        }
    }

    [[nodiscard]] static constexpr std::size_t stripeCount() noexcept {
        return StripeCount;
    }

    [[nodiscard]] static constexpr std::size_t stripeStrideBytes() noexcept {
        return sizeof(CacheLineAlignedAtomicCounter);
    }

  private:
    [[nodiscard]] static std::size_t resolveCurrentThreadStripeIndex() noexcept {
        static std::atomic<std::size_t> nextStripeAssignment{0U};
        thread_local const std::size_t threadStripeIndex =
            nextStripeAssignment.fetch_add(1U, std::memory_order_relaxed) & (StripeCount - 1U);
        return threadStripeIndex;
    }

    mutable std::array<CacheLineAlignedAtomicCounter, StripeCount> stripes_{};
};

} // namespace derivean::engine::concurrency
