#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/service/MultiProducerSingleConsumerRingBuffer.hpp"

#include <atomic>
#include <cstddef>
#include <memory>
#include <utility>

namespace derivean::engine::concurrency {

// Lock-free bounded object recycling pool backed by MultiProducerSingleConsumerRingBuffer: any thread dropping a
// retired snapshot/buffer pushes lock-free without contending on a mutex, while single-consumer pop uses a non-blocking
// atomic_flag guard so rare concurrent acquirers fall back to fresh allocation instead of spinning or locking.
template <typename ObjectType> class alignas(cacheLineAlignmentBytes) BoundedLockFreeObjectPool final {
  public:
    explicit BoundedLockFreeObjectPool(std::size_t minimumCapacity) : availableObjects_(minimumCapacity) {
    }

    BoundedLockFreeObjectPool(const BoundedLockFreeObjectPool&) = delete;
    BoundedLockFreeObjectPool& operator=(const BoundedLockFreeObjectPool&) = delete;
    BoundedLockFreeObjectPool(BoundedLockFreeObjectPool&&) = delete;
    BoundedLockFreeObjectPool& operator=(BoundedLockFreeObjectPool&&) = delete;

    // Non-blocking acquire returning a recycled object matching predicate (or nullptr if none ready / contended).
    template <typename Predicate>
    [[nodiscard]] std::unique_ptr<ObjectType> tryAcquireMatching(Predicate&& predicate) noexcept {
        if (consumerActive_.test_and_set(std::memory_order_acquire)) {
            return nullptr;
        }
        const ScopedConsumerFlagRelease guard{consumerActive_};
        std::unique_ptr<ObjectType> candidate;
        while (availableObjects_.tryPop(candidate)) {
            if (candidate && predicate(*candidate)) {
                return candidate;
            }
            candidate.reset();
        }
        return nullptr;
    }

    [[nodiscard]] std::unique_ptr<ObjectType> tryAcquire() noexcept {
        return tryAcquireMatching([](const ObjectType&) noexcept {
            return true;
        });
    }

    // Lock-free multi-producer release; if the bounded ring is full, retired is destroyed immediately outside any lock.
    void release(std::unique_ptr<ObjectType> retired) noexcept {
        if (!retired) {
            return;
        }
        static_cast<void>(availableObjects_.tryPush(std::move(retired)));
    }

    [[nodiscard]] std::size_t capacity() const noexcept {
        return availableObjects_.capacity();
    }

  private:
    struct ScopedConsumerFlagRelease final {
        std::atomic_flag& flag;

        ~ScopedConsumerFlagRelease() noexcept {
            flag.clear(std::memory_order_release);
        }
    };

    MultiProducerSingleConsumerRingBuffer<std::unique_ptr<ObjectType>> availableObjects_;
    alignas(cacheLineAlignmentBytes) std::atomic_flag consumerActive_{};
};

} // namespace derivean::engine::concurrency
