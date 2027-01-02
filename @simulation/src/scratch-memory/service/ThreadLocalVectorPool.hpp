#pragma once

#include "scratch-memory/schema/CacheLineAlignedAllocator.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::simulation::scratchMemory {

// Per-thread reusable free-list of std::vector allocations shared across sequential Deep-Time subsystems so peak
// scratch memory equals max(subsystem) instead of sum(subsystems) with zero allocator churn.
template <typename ElementType, typename AllocatorType = std::allocator<ElementType>>
class ThreadLocalTypedVectorPool final {
  public:
    using VectorType = std::vector<ElementType, AllocatorType>;
    static constexpr std::size_t maximumRetainedBufferCount = 64U;

    [[nodiscard]] VectorType acquire(std::size_t minimumCapacity = 0U) noexcept {
        if (availableBuffers_.empty()) {
            return {};
        }
        std::size_t chosenIndex = availableBuffers_.size() - 1U;
        if (minimumCapacity > 0U) {
            std::size_t bestFittingIndex = availableBuffers_.size();
            std::size_t bestFittingCapacity = 0U;
            std::size_t largestIndex = 0U;
            std::size_t largestCapacity = availableBuffers_[0U].capacity();
            for (std::size_t index = 0U; index < availableBuffers_.size(); ++index) {
                const std::size_t capacity = availableBuffers_[index].capacity();
                if (capacity >= minimumCapacity &&
                    (bestFittingIndex == availableBuffers_.size() || capacity < bestFittingCapacity)) {
                    bestFittingIndex = index;
                    bestFittingCapacity = capacity;
                }
                if (capacity > largestCapacity) {
                    largestIndex = index;
                    largestCapacity = capacity;
                }
            }
            chosenIndex = (bestFittingIndex < availableBuffers_.size()) ? bestFittingIndex : largestIndex;
        }
        VectorType acquired = std::move(availableBuffers_[chosenIndex]);
        if (chosenIndex + 1U < availableBuffers_.size()) {
            availableBuffers_[chosenIndex] = std::move(availableBuffers_.back());
        }
        availableBuffers_.pop_back();
        acquired.clear();
        return acquired;
    }

    void release(VectorType&& returnedBuffer) noexcept {
        if (returnedBuffer.capacity() == 0U) {
            return;
        }
        returnedBuffer.clear();
        if (availableBuffers_.size() >= maximumRetainedBufferCount) {
            return;
        }
        try {
            availableBuffers_.push_back(std::move(returnedBuffer));
        } catch (...) {
            // Drop the buffer cleanly if free-list metadata growth ever fails.
        }
    }

    friend void swap(ThreadLocalTypedVectorPool& left, ThreadLocalTypedVectorPool& right) noexcept {
        left.availableBuffers_.swap(right.availableBuffers_);
    }

  private:
    std::vector<VectorType> availableBuffers_{};
};

template <typename ElementType, typename AllocatorType = std::allocator<ElementType>>
[[nodiscard]] inline ThreadLocalTypedVectorPool<ElementType, AllocatorType>& acquireCurrentThreadVectorPool() noexcept {
    thread_local ManagedThreadLocalScratch<ThreadLocalTypedVectorPool<ElementType, AllocatorType>> managedPool{};
    return managedPool.get();
}

template <typename ElementType, typename AllocatorType>
inline void borrowPooledVector(std::vector<ElementType, AllocatorType>& targetVector,
                               std::size_t minimumCapacity = 0U) noexcept {
    if (targetVector.capacity() < minimumCapacity) {
        std::vector<ElementType, AllocatorType> pooled =
            acquireCurrentThreadVectorPool<ElementType, AllocatorType>().acquire(minimumCapacity);
        if (pooled.capacity() > targetVector.capacity()) {
            if (targetVector.capacity() > 0U) {
                acquireCurrentThreadVectorPool<ElementType, AllocatorType>().release(std::move(targetVector));
            }
            targetVector = std::move(pooled);
        } else if (pooled.capacity() > 0U) {
            acquireCurrentThreadVectorPool<ElementType, AllocatorType>().release(std::move(pooled));
        }
    }
    targetVector.clear();
}

template <typename ElementType, typename AllocatorType>
inline void returnPooledVector(std::vector<ElementType, AllocatorType>& sourceVector) noexcept {
    if (sourceVector.capacity() > 0U) {
        std::vector<ElementType, AllocatorType> detachedBuffer{};
        detachedBuffer.swap(sourceVector);
        acquireCurrentThreadVectorPool<ElementType, AllocatorType>().release(std::move(detachedBuffer));
    } else {
        sourceVector.clear();
    }
}

// RAII handle borrowing a warm std::vector from the current thread's pool and returning it on scope exit.
template <typename ElementType, typename AllocatorType = std::allocator<ElementType>> class ScopedPooledVector final {
  public:
    using VectorType = std::vector<ElementType, AllocatorType>;

    explicit ScopedPooledVector(std::size_t minimumCapacity = 0U) noexcept
        : values_(acquireCurrentThreadVectorPool<ElementType, AllocatorType>().acquire(minimumCapacity)) {
    }

    ~ScopedPooledVector() noexcept {
        returnPooledVector(values_);
    }

    ScopedPooledVector(const ScopedPooledVector&) = delete;
    ScopedPooledVector& operator=(const ScopedPooledVector&) = delete;
    ScopedPooledVector(ScopedPooledVector&&) = delete;
    ScopedPooledVector& operator=(ScopedPooledVector&&) = delete;

    [[nodiscard]] VectorType& get() noexcept {
        return values_;
    }

    [[nodiscard]] const VectorType& get() const noexcept {
        return values_;
    }

  private:
    VectorType values_;
};

template <typename ElementType>
using ScopedPooledAlignedVector = ScopedPooledVector<ElementType, CacheLineAlignedAllocator<ElementType>>;

// RAII guard that borrows a workspace's transient vectors from ThreadLocalTypedVectorPool on entry and returns them
// on scope exit (including early returns or exceptions) so sequential subsystems share one physical RAM pool.
template <typename WorkspaceType> class ScopedPooledWorkspace final {
  public:
    explicit ScopedPooledWorkspace(WorkspaceType& workspace, std::size_t minimumColumnCapacity = 0U,
                                   std::size_t minimumEdgeCapacity = 0U) noexcept
        : workspace_(workspace) {
        workspace_.borrowScratchBuffersFromPool(minimumColumnCapacity, minimumEdgeCapacity);
    }

    ~ScopedPooledWorkspace() noexcept {
        workspace_.returnScratchBuffersToPool();
    }

    ScopedPooledWorkspace(const ScopedPooledWorkspace&) = delete;
    ScopedPooledWorkspace& operator=(const ScopedPooledWorkspace&) = delete;
    ScopedPooledWorkspace(ScopedPooledWorkspace&&) = delete;
    ScopedPooledWorkspace& operator=(ScopedPooledWorkspace&&) = delete;

  private:
    WorkspaceType& workspace_;
};

} // namespace derivean::simulation::scratchMemory
