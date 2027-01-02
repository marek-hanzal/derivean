#pragma once

#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::simulation::scratchMemory {

// Per-thread reusable free-list of std::vector<ElementType> allocations shared across sequential Deep-Time
// subsystems so peak scratch memory equals max(subsystem) instead of sum(subsystems) with zero allocator churn.
template <typename ElementType> class ThreadLocalTypedVectorPool final {
  public:
    static constexpr std::size_t maximumRetainedBufferCount = 64U;

    [[nodiscard]] std::vector<ElementType> acquire(std::size_t minimumCapacity = 0U) noexcept {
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
        std::vector<ElementType> acquired = std::move(availableBuffers_[chosenIndex]);
        if (chosenIndex + 1U < availableBuffers_.size()) {
            availableBuffers_[chosenIndex] = std::move(availableBuffers_.back());
        }
        availableBuffers_.pop_back();
        acquired.clear();
        return acquired;
    }

    void release(std::vector<ElementType>&& returnedBuffer) noexcept {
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
    std::vector<std::vector<ElementType>> availableBuffers_{};
};

template <typename ElementType>
[[nodiscard]] inline ThreadLocalTypedVectorPool<ElementType>& acquireCurrentThreadVectorPool() noexcept {
    thread_local ManagedThreadLocalScratch<ThreadLocalTypedVectorPool<ElementType>> managedPool{};
    return managedPool.get();
}

template <typename ElementType>
inline void borrowPooledVector(std::vector<ElementType>& targetVector, std::size_t minimumCapacity = 0U) noexcept {
    if (targetVector.capacity() < minimumCapacity) {
        std::vector<ElementType> pooled = acquireCurrentThreadVectorPool<ElementType>().acquire(minimumCapacity);
        if (pooled.capacity() > targetVector.capacity()) {
            if (targetVector.capacity() > 0U) {
                acquireCurrentThreadVectorPool<ElementType>().release(std::move(targetVector));
            }
            targetVector = std::move(pooled);
        } else if (pooled.capacity() > 0U) {
            acquireCurrentThreadVectorPool<ElementType>().release(std::move(pooled));
        }
    }
    targetVector.clear();
}

template <typename ElementType> inline void returnPooledVector(std::vector<ElementType>& sourceVector) noexcept {
    if (sourceVector.capacity() > 0U) {
        std::vector<ElementType> detachedBuffer{};
        detachedBuffer.swap(sourceVector);
        acquireCurrentThreadVectorPool<ElementType>().release(std::move(detachedBuffer));
    } else {
        sourceVector.clear();
    }
}

// RAII handle borrowing a warm std::vector<ElementType> from the current thread's pool and returning it on scope exit.
template <typename ElementType> class ScopedPooledVector final {
  public:
    explicit ScopedPooledVector(std::size_t minimumCapacity = 0U) noexcept
        : values_(acquireCurrentThreadVectorPool<ElementType>().acquire(minimumCapacity)) {
    }

    ~ScopedPooledVector() noexcept {
        returnPooledVector(values_);
    }

    ScopedPooledVector(const ScopedPooledVector&) = delete;
    ScopedPooledVector& operator=(const ScopedPooledVector&) = delete;
    ScopedPooledVector(ScopedPooledVector&&) = delete;
    ScopedPooledVector& operator=(ScopedPooledVector&&) = delete;

    [[nodiscard]] std::vector<ElementType>& get() noexcept {
        return values_;
    }

    [[nodiscard]] const std::vector<ElementType>& get() const noexcept {
        return values_;
    }

  private:
    std::vector<ElementType> values_;
};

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
