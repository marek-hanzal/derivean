#include "performance-benchmark/service/FrameAllocationCounter.hpp"

#include "desktop/fn/DesktopFrameProfilerHooks.hpp"
#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/service/FrameAllocationTracker.hpp"

#if !DERIVEAN_ENABLE_FRAME_PROFILER
#include <SDL3/SDL_stdinc.h>
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <new>

#if defined(_WIN32)
#include <malloc.h>
#endif
#endif

namespace derivean::application::benchmark {

#if DERIVEAN_ENABLE_FRAME_PROFILER

namespace {

constinit engine::frameProfiler::FrameAllocationCounters baselineAllocationCounters{};

} // namespace

bool installSdlAllocationTracking() noexcept {
    return installDesktopSdlAllocationTracking();
}

void beginFrameAllocationMeasurement() noexcept {
    engine::frameProfiler::beginAllocationTrackingScope();
    baselineAllocationCounters = engine::frameProfiler::readCumulativeHeapAllocationCounters();
}

FrameAllocationSnapshot finishFrameAllocationMeasurement() noexcept {
    const engine::frameProfiler::FrameAllocationCounters endingCounters =
        engine::frameProfiler::readCumulativeHeapAllocationCounters();
    engine::frameProfiler::endAllocationTrackingScope();
    const engine::frameProfiler::FrameAllocationCounters delta = endingCounters.deltaSince(baselineAllocationCounters);
    return FrameAllocationSnapshot{
        .operatorNewAllocationCount = delta.operatorNewAllocationCount,
        .sdlMemoryAllocationCount = delta.externalAllocationCount,
        .allocatedByteCount = delta.allocatedByteCount,
    };
}

#else

namespace {

constinit std::atomic<bool> allocationTrackingActive{false};
constinit std::atomic<std::uint64_t> operatorNewAllocationCounter{0U};
constinit std::atomic<std::uint64_t> sdlAllocationCounter{0U};
constinit std::atomic<std::uint64_t> allocatedByteCounter{0U};

void recordOperatorNewAllocation(std::size_t requestedBytes) noexcept {
    if (allocationTrackingActive.load(std::memory_order_relaxed)) {
        operatorNewAllocationCounter.fetch_add(1U, std::memory_order_relaxed);
        allocatedByteCounter.fetch_add(static_cast<std::uint64_t>(requestedBytes), std::memory_order_relaxed);
    }
}

void recordSdlAllocation(std::size_t requestedBytes) noexcept {
    if (allocationTrackingActive.load(std::memory_order_relaxed)) {
        sdlAllocationCounter.fetch_add(1U, std::memory_order_relaxed);
        allocatedByteCounter.fetch_add(static_cast<std::uint64_t>(requestedBytes), std::memory_order_relaxed);
    }
}

void* trackedSdlAllocate(std::size_t byteCount) {
    recordSdlAllocation(byteCount);
    return std::malloc(byteCount);
}

void* trackedSdlZeroAllocate(std::size_t elementCount, std::size_t elementBytes) {
    recordSdlAllocation(elementCount * elementBytes);
    return std::calloc(elementCount, elementBytes);
}

void* trackedSdlReallocate(void* existingPointer, std::size_t byteCount) {
    recordSdlAllocation(byteCount);
    return std::realloc(existingPointer, byteCount);
}

void trackedSdlDeallocate(void* pointer) {
    std::free(pointer);
}

void* allocateUnalignedMemory(std::size_t requestedBytes) noexcept {
    const std::size_t effectiveBytes = requestedBytes > 0U ? requestedBytes : 1U;
    recordOperatorNewAllocation(effectiveBytes);
    return std::malloc(effectiveBytes);
}

void* allocateAlignedMemory(std::size_t requestedBytes, std::size_t alignmentBytes) noexcept {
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

void releaseAlignedMemory(void* pointer) noexcept {
#if defined(_WIN32)
    _aligned_free(pointer);
#else
    std::free(pointer);
#endif
}

} // namespace

bool installSdlAllocationTracking() noexcept {
    return SDL_SetMemoryFunctions(&trackedSdlAllocate, &trackedSdlZeroAllocate, &trackedSdlReallocate,
                                  &trackedSdlDeallocate);
}

void beginFrameAllocationMeasurement() noexcept {
    operatorNewAllocationCounter.store(0U, std::memory_order_relaxed);
    sdlAllocationCounter.store(0U, std::memory_order_relaxed);
    allocatedByteCounter.store(0U, std::memory_order_relaxed);
    allocationTrackingActive.store(true, std::memory_order_seq_cst);
}

FrameAllocationSnapshot finishFrameAllocationMeasurement() noexcept {
    allocationTrackingActive.store(false, std::memory_order_seq_cst);
    return FrameAllocationSnapshot{
        .operatorNewAllocationCount = operatorNewAllocationCounter.load(std::memory_order_relaxed),
        .sdlMemoryAllocationCount = sdlAllocationCounter.load(std::memory_order_relaxed),
        .allocatedByteCount = allocatedByteCounter.load(std::memory_order_relaxed),
    };
}

#endif

} // namespace derivean::application::benchmark

#if !DERIVEAN_ENABLE_FRAME_PROFILER

void* operator new(std::size_t requestedBytes) {
    if (void* pointer = derivean::application::benchmark::allocateUnalignedMemory(requestedBytes); pointer != nullptr) {
        return pointer;
    }
    throw std::bad_alloc{};
}

void* operator new[](std::size_t requestedBytes) {
    return ::operator new(requestedBytes);
}

void* operator new(std::size_t requestedBytes, const std::nothrow_t&) noexcept {
    return derivean::application::benchmark::allocateUnalignedMemory(requestedBytes);
}

void* operator new[](std::size_t requestedBytes, const std::nothrow_t&) noexcept {
    return derivean::application::benchmark::allocateUnalignedMemory(requestedBytes);
}

void* operator new(std::size_t requestedBytes, std::align_val_t alignment) {
    if (void* pointer = derivean::application::benchmark::allocateAlignedMemory(requestedBytes,
                                                                                static_cast<std::size_t>(alignment));
        pointer != nullptr) {
        return pointer;
    }
    throw std::bad_alloc{};
}

void* operator new[](std::size_t requestedBytes, std::align_val_t alignment) {
    return ::operator new(requestedBytes, alignment);
}

void* operator new(std::size_t requestedBytes, std::align_val_t alignment, const std::nothrow_t&) noexcept {
    return derivean::application::benchmark::allocateAlignedMemory(requestedBytes, static_cast<std::size_t>(alignment));
}

void* operator new[](std::size_t requestedBytes, std::align_val_t alignment, const std::nothrow_t&) noexcept {
    return derivean::application::benchmark::allocateAlignedMemory(requestedBytes, static_cast<std::size_t>(alignment));
}

void operator delete(void* pointer) noexcept {
    std::free(pointer);
}

void operator delete[](void* pointer) noexcept {
    std::free(pointer);
}

void operator delete(void* pointer, std::size_t) noexcept {
    std::free(pointer);
}

void operator delete[](void* pointer, std::size_t) noexcept {
    std::free(pointer);
}

void operator delete(void* pointer, const std::nothrow_t&) noexcept {
    std::free(pointer);
}

void operator delete[](void* pointer, const std::nothrow_t&) noexcept {
    std::free(pointer);
}

void operator delete(void* pointer, std::align_val_t) noexcept {
    derivean::application::benchmark::releaseAlignedMemory(pointer);
}

void operator delete[](void* pointer, std::align_val_t) noexcept {
    derivean::application::benchmark::releaseAlignedMemory(pointer);
}

void operator delete(void* pointer, std::size_t, std::align_val_t) noexcept {
    derivean::application::benchmark::releaseAlignedMemory(pointer);
}

void operator delete[](void* pointer, std::size_t, std::align_val_t) noexcept {
    derivean::application::benchmark::releaseAlignedMemory(pointer);
}

void operator delete(void* pointer, std::align_val_t, const std::nothrow_t&) noexcept {
    derivean::application::benchmark::releaseAlignedMemory(pointer);
}

void operator delete[](void* pointer, std::align_val_t, const std::nothrow_t&) noexcept {
    derivean::application::benchmark::releaseAlignedMemory(pointer);
}

#endif
