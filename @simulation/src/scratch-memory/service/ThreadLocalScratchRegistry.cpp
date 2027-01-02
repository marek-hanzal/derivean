#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

#include "scratch-memory/fn/ReleaseSimulationScratchMemory.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::scratchMemory {
namespace {

// Trivial raw-pointer TLS head never suffers static-destruction-order hazards when thread_local nodes tear down.
thread_local ThreadLocalScratchNode* currentThreadScratchListHead = nullptr;

std::atomic<std::uint64_t> globalScratchReleaseGeneration{0U};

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

    if (workQueue == nullptr || workQueue->threadCount() <= 1U) {
        return;
    }
    const std::size_t sweepTaskCount = workQueue->threadCount() * 8U;
    workQueue->runBatch(sweepTaskCount, [releaseGeneration](std::size_t) noexcept {
        if (lastReleasedGeneration != releaseGeneration) {
            lastReleasedGeneration = releaseGeneration;
            releaseCurrentThreadScratchMemory();
        }
    });
}

} // namespace derivean::simulation::scratchMemory
