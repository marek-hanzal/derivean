#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

#include "scratch-memory/fn/ReleaseSimulationScratchMemory.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <thread>

namespace derivean::simulation::scratchMemory {
namespace {

using ProcessScratchReleaseCallback = void (*)() noexcept;

// Trivial raw-pointer TLS head never suffers static-destruction-order hazards when thread_local nodes tear down.
thread_local ThreadLocalScratchNode* currentThreadScratchListHead = nullptr;

std::atomic<std::uint64_t> globalScratchReleaseGeneration{0U};

// Lock-free trivially-destructible fixed-capacity callback registry avoids static-destruction-order and heap hazards.
constexpr std::size_t maximumProcessScratchReleaseCallbacks = 32U;
std::array<std::atomic<ProcessScratchReleaseCallback>, maximumProcessScratchReleaseCallbacks>
    processScratchReleaseCallbacks{};

void releaseRegisteredProcessScratchCaches() noexcept {
    for (const auto& callbackSlot : processScratchReleaseCallbacks) {
        if (const ProcessScratchReleaseCallback callback = callbackSlot.load(std::memory_order_acquire);
            callback != nullptr) {
            callback();
        }
    }
}

} // namespace

namespace detail {

void registerCurrentThreadScratchNode(ThreadLocalScratchNode& node) noexcept {
    node.previousNode = nullptr;
    node.nextNode = currentThreadScratchListHead;
    if (currentThreadScratchListHead != nullptr) {
        currentThreadScratchListHead->previousNode = &node;
    }
    currentThreadScratchListHead = &node;
}

void unregisterCurrentThreadScratchNode(ThreadLocalScratchNode& node) noexcept {
    if (node.previousNode != nullptr) {
        node.previousNode->nextNode = node.nextNode;
    } else if (currentThreadScratchListHead == &node) {
        currentThreadScratchListHead = node.nextNode;
    }
    if (node.nextNode != nullptr) {
        node.nextNode->previousNode = node.previousNode;
    }
    node.previousNode = nullptr;
    node.nextNode = nullptr;
}

void registerProcessScratchReleaseCallback(void (*releaseCallback)() noexcept) noexcept {
    if (releaseCallback == nullptr) {
        return;
    }
    for (auto& callbackSlot : processScratchReleaseCallbacks) {
        ProcessScratchReleaseCallback existing = callbackSlot.load(std::memory_order_acquire);
        if (existing == releaseCallback) {
            return;
        }
        if (existing == nullptr) {
            if (callbackSlot.compare_exchange_strong(existing, releaseCallback, std::memory_order_acq_rel,
                                                     std::memory_order_acquire) ||
                existing == releaseCallback) {
                return;
            }
        }
    }
}

} // namespace detail

void releaseCurrentThreadScratchMemory() noexcept {
    for (ThreadLocalScratchNode* cursor = currentThreadScratchListHead; cursor != nullptr; cursor = cursor->nextNode) {
        if (cursor->releaseCallback != nullptr && cursor->storagePointer != nullptr) {
            cursor->releaseCallback(cursor->storagePointer);
        }
    }
}

void releaseSimulationScratchMemory(core::WorkQueue* workQueue) {
    const std::uint64_t releaseGeneration =
        globalScratchReleaseGeneration.fetch_add(1U, std::memory_order_acq_rel) + 1U;
    thread_local std::uint64_t lastReleasedGeneration = 0U;
    lastReleasedGeneration = releaseGeneration;
    releaseCurrentThreadScratchMemory();

    if (workQueue != nullptr && workQueue->threadCount() > 1U) {
        const std::size_t expectedWorkerCount = workQueue->threadCount();
        const std::size_t sweepTaskCount = expectedWorkerCount * 4U;
        std::atomic<std::size_t> reachedThreadCount{1U};
        workQueue->runBatch(
            sweepTaskCount, [releaseGeneration, expectedWorkerCount, &reachedThreadCount](std::size_t) noexcept {
                if (lastReleasedGeneration != releaseGeneration) {
                    lastReleasedGeneration = releaseGeneration;
                    releaseCurrentThreadScratchMemory();
                    reachedThreadCount.fetch_add(1U, std::memory_order_acq_rel);
                } else {
                    // Briefly yield so idle sibling workers can pick up remaining sweep tasks instead of one thread
                    // draining the batch before siblings wake.
                    for (std::size_t yieldStep = 0U;
                         yieldStep < 32U && reachedThreadCount.load(std::memory_order_acquire) < expectedWorkerCount;
                         ++yieldStep) {
                        std::this_thread::yield();
                    }
                }
            });
    }

    releaseRegisteredProcessScratchCaches();
}

} // namespace derivean::simulation::scratchMemory
