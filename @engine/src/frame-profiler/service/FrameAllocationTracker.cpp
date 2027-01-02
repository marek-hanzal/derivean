#include "frame-profiler/service/FrameAllocationTracker.hpp"

#if DERIVEAN_ENABLE_FRAME_PROFILER

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "string-identifier/constant/StringIdentifierConstants.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <new>

#if defined(_WIN32)
#include <malloc.h>
#endif

namespace derivean::engine::frameProfiler {
namespace {

// Each thread stripe occupies one dedicated 128-byte cache line (Apple Silicon L2 coherence granule, docs/credits.md)
// and uses constinit static storage with zero thread_local dependencies so early startup allocations remain safe.
struct alignas(concurrency::cacheLineAlignmentBytes) AllocationCounterStripe {
    std::atomic<std::uint64_t> operatorNewAllocationCount{0U};
    std::atomic<std::uint64_t> externalAllocationCount{0U};
    std::atomic<std::uint64_t> allocatedByteCount{0U};
};

static_assert(alignof(AllocationCounterStripe) == concurrency::cacheLineAlignmentBytes);
static_assert(sizeof(AllocationCounterStripe) == concurrency::cacheLineAlignmentBytes);

constinit std::atomic<std::uint32_t> activeAllocationTrackingScopes{0U};
constinit std::array<AllocationCounterStripe, frameProfilerAllocationStripeCount> allocationCounterStripes{};

[[nodiscard]] std::size_t selectAllocationStripeIndex(const void* stackAddress) noexcept {
    const auto stackRegionKey = static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(stackAddress)) >> 19U;
    const std::uint64_t mixedKey = stackRegionKey * stringIdentifier::splitMix64GoldenGamma;
    return static_cast<std::size_t>((mixedKey >> 60U) & (frameProfilerAllocationStripeCount - 1U));
}

#if !DERIVEAN_FRAME_PROFILER_SANITIZER_ACTIVE

void recordOperatorNewAllocation(std::size_t requestedBytes) noexcept {
    if (activeAllocationTrackingScopes.load(std::memory_order_relaxed) == 0U) {
        return;
    }
    const std::size_t stripeIndex = selectAllocationStripeIndex(&requestedBytes);
    allocationCounterStripes[stripeIndex].operatorNewAllocationCount.fetch_add(1U, std::memory_order_relaxed);
    allocationCounterStripes[stripeIndex].allocatedByteCount.fetch_add(static_cast<std::uint64_t>(requestedBytes),
                                                                       std::memory_order_relaxed);
}

[[nodiscard]] void* allocateUnalignedMemory(std::size_t requestedBytes) noexcept {
    const std::size_t effectiveBytes = requestedBytes > 0U ? requestedBytes : 1U;
    recordOperatorNewAllocation(effectiveBytes);
    return std::malloc(effectiveBytes);
}

[[nodiscard]] void* allocateAlignedMemory(std::size_t requestedBytes, std::size_t alignmentBytes) noexcept {
    const std::size_t effectiveBytes = requestedBytes > 0U ? requestedBytes : 1U;
    const std::size_t effectiveAlignment = std::max(alignmentBytes, sizeof(void*));
    recordOperatorNewAllocation(effectiveBytes);
#if defined(_WIN32)
    return _aligned_malloc(effectiveBytes, effectiveAlignment);
#else
    void* memoryPointer = nullptr;
    if (posix_memalign(&memoryPointer, effectiveAlignment, effectiveBytes) != 0) {
        return nullptr;
    }
    return memoryPointer;
#endif
}

[[nodiscard]] void* allocateThrowingUnalignedMemory(std::size_t requestedBytes) {
    for (;;) {
        if (void* memoryPointer = allocateUnalignedMemory(requestedBytes); memoryPointer != nullptr) {
            return memoryPointer;
        }
        const std::new_handler currentHandler = std::get_new_handler();
        if (currentHandler == nullptr) {
            throw std::bad_alloc{};
        }
        currentHandler();
    }
}

[[nodiscard]] void* allocateThrowingAlignedMemory(std::size_t requestedBytes, std::size_t alignmentBytes) {
    for (;;) {
        if (void* memoryPointer = allocateAlignedMemory(requestedBytes, alignmentBytes); memoryPointer != nullptr) {
            return memoryPointer;
        }
        const std::new_handler currentHandler = std::get_new_handler();
        if (currentHandler == nullptr) {
            throw std::bad_alloc{};
        }
        currentHandler();
    }
}

void releaseAlignedMemory(void* memoryPointer) noexcept {
#if defined(_WIN32)
    _aligned_free(memoryPointer);
#else
    std::free(memoryPointer);
#endif
}

#endif

} // namespace

void beginAllocationTrackingScope() noexcept {
    activeAllocationTrackingScopes.fetch_add(1U, std::memory_order_seq_cst);
}

void endAllocationTrackingScope() noexcept {
    std::uint32_t currentScopes = activeAllocationTrackingScopes.load(std::memory_order_relaxed);
    while (currentScopes > 0U &&
           !activeAllocationTrackingScopes.compare_exchange_weak(
               currentScopes, currentScopes - 1U, std::memory_order_seq_cst, std::memory_order_relaxed)) {
    }
}

void recordExternalHeapAllocation(std::size_t requestedBytes) noexcept {
    if (activeAllocationTrackingScopes.load(std::memory_order_relaxed) == 0U) {
        return;
    }
    const std::size_t stripeIndex = selectAllocationStripeIndex(&requestedBytes);
    allocationCounterStripes[stripeIndex].externalAllocationCount.fetch_add(1U, std::memory_order_relaxed);
    allocationCounterStripes[stripeIndex].allocatedByteCount.fetch_add(static_cast<std::uint64_t>(requestedBytes),
                                                                       std::memory_order_relaxed);
}

FrameAllocationCounters readCumulativeHeapAllocationCounters() noexcept {
    FrameAllocationCounters totals{};
    for (const AllocationCounterStripe& stripe : allocationCounterStripes) {
        totals.operatorNewAllocationCount += stripe.operatorNewAllocationCount.load(std::memory_order_relaxed);
        totals.externalAllocationCount += stripe.externalAllocationCount.load(std::memory_order_relaxed);
        totals.allocatedByteCount += stripe.allocatedByteCount.load(std::memory_order_relaxed);
    }
    return totals;
}

bool isOperatorNewInterceptionActive() noexcept {
#if !DERIVEAN_FRAME_PROFILER_SANITIZER_ACTIVE
    return true;
#else
    return false;
#endif
}

} // namespace derivean::engine::frameProfiler

#if !DERIVEAN_FRAME_PROFILER_SANITIZER_ACTIVE

void* operator new(std::size_t requestedBytes) {
    return derivean::engine::frameProfiler::allocateThrowingUnalignedMemory(requestedBytes);
}

void* operator new[](std::size_t requestedBytes) {
    return ::operator new(requestedBytes);
}

void* operator new(std::size_t requestedBytes, const std::nothrow_t&) noexcept {
    return derivean::engine::frameProfiler::allocateUnalignedMemory(requestedBytes);
}

void* operator new[](std::size_t requestedBytes, const std::nothrow_t&) noexcept {
    return derivean::engine::frameProfiler::allocateUnalignedMemory(requestedBytes);
}

void* operator new(std::size_t requestedBytes, std::align_val_t alignment) {
    return derivean::engine::frameProfiler::allocateThrowingAlignedMemory(requestedBytes,
                                                                          static_cast<std::size_t>(alignment));
}

void* operator new[](std::size_t requestedBytes, std::align_val_t alignment) {
    return ::operator new(requestedBytes, alignment);
}

void* operator new(std::size_t requestedBytes, std::align_val_t alignment, const std::nothrow_t&) noexcept {
    return derivean::engine::frameProfiler::allocateAlignedMemory(requestedBytes, static_cast<std::size_t>(alignment));
}

void* operator new[](std::size_t requestedBytes, std::align_val_t alignment, const std::nothrow_t&) noexcept {
    return derivean::engine::frameProfiler::allocateAlignedMemory(requestedBytes, static_cast<std::size_t>(alignment));
}

void operator delete(void* memoryPointer) noexcept {
    std::free(memoryPointer);
}

void operator delete[](void* memoryPointer) noexcept {
    std::free(memoryPointer);
}

void operator delete(void* memoryPointer, std::size_t) noexcept {
    std::free(memoryPointer);
}

void operator delete[](void* memoryPointer, std::size_t) noexcept {
    std::free(memoryPointer);
}

void operator delete(void* memoryPointer, const std::nothrow_t&) noexcept {
    std::free(memoryPointer);
}

void operator delete[](void* memoryPointer, const std::nothrow_t&) noexcept {
    std::free(memoryPointer);
}

void operator delete(void* memoryPointer, std::align_val_t) noexcept {
    derivean::engine::frameProfiler::releaseAlignedMemory(memoryPointer);
}

void operator delete[](void* memoryPointer, std::align_val_t) noexcept {
    derivean::engine::frameProfiler::releaseAlignedMemory(memoryPointer);
}

void operator delete(void* memoryPointer, std::size_t, std::align_val_t) noexcept {
    derivean::engine::frameProfiler::releaseAlignedMemory(memoryPointer);
}

void operator delete[](void* memoryPointer, std::size_t, std::align_val_t) noexcept {
    derivean::engine::frameProfiler::releaseAlignedMemory(memoryPointer);
}

void operator delete(void* memoryPointer, std::align_val_t, const std::nothrow_t&) noexcept {
    derivean::engine::frameProfiler::releaseAlignedMemory(memoryPointer);
}

void operator delete[](void* memoryPointer, std::align_val_t, const std::nothrow_t&) noexcept {
    derivean::engine::frameProfiler::releaseAlignedMemory(memoryPointer);
}

#endif

#endif
