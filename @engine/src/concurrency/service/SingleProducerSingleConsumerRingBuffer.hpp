// Cohesive bounded 128-byte-padded lock-free SPSC ring buffer (268 lines): owns aligned raw slot storage, cached
// producer/consumer shadows, single-element and batch acquire/release handoff, and exception-safe teardown.
#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/fn/RingBufferStorageHelpers.hpp"
#include "concurrency/schema/RingBufferControlLayout.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <memory>
#include <new>
#include <optional>
#include <span>
#include <type_traits>
#include <utility>

namespace derivean::engine::concurrency {

namespace detail {

template <typename ValueType> struct SingleProducerRingSlot {
    alignas(ValueType) std::array<std::byte, sizeof(ValueType)> storage{};
};

struct alignas(cacheLineAlignmentBytes) SingleProducerRingProducerState {
    std::atomic<std::size_t> producerWriteIndex{0U};
    std::size_t cachedConsumerReadIndex = 0U;
};

struct alignas(cacheLineAlignmentBytes) SingleProducerRingConsumerState {
    std::atomic<std::size_t> consumerReadIndex{0U};
    std::size_t cachedProducerWriteIndex = 0U;
};

} // namespace detail

// Bounded, zero-allocation, 128-byte-padded lock-free SPSC ring buffer with cached producer/consumer shadows
// (Lamport 1983; Rigtorp 2020; ISO C++23 N4950 [atomics.order], docs/credits.md). Steady-state pushes and pops avoid
// cross-core atomic loads until a shadow indicates full or empty, eliminating cache-line bouncing on Apple Silicon.
template <typename ValueType>
class alignas(cacheLineAlignmentBytes) SingleProducerSingleConsumerRingBuffer final
    : public detail::RingBufferControlBase<detail::SingleProducerRingSlot<ValueType>,
                                           detail::SingleProducerRingProducerState,
                                           detail::SingleProducerRingConsumerState> {
  public:
    static_assert(std::atomic<std::size_t>::is_always_lock_free);
    static_assert(std::is_move_constructible_v<ValueType>);

    explicit SingleProducerSingleConsumerRingBuffer(std::size_t minimumCapacity) {
        const std::size_t capacity = detail::normalizeRingBufferCapacity(minimumCapacity);
        this->control_.bufferDescriptor.slots =
            detail::allocateAlignedRingSlots<detail::SingleProducerRingSlot<ValueType>>(capacity);
        this->control_.bufferDescriptor.capacity = capacity;
        this->control_.bufferDescriptor.indexMask = capacity - 1U;
    }

    ~SingleProducerSingleConsumerRingBuffer() noexcept {
        drainAndDestroyRemainingElements();
        detail::deallocateAlignedRingSlots(this->control_.bufferDescriptor.slots);
        this->control_.bufferDescriptor.slots = nullptr;
    }

    SingleProducerSingleConsumerRingBuffer(const SingleProducerSingleConsumerRingBuffer&) = delete;
    SingleProducerSingleConsumerRingBuffer& operator=(const SingleProducerSingleConsumerRingBuffer&) = delete;
    SingleProducerSingleConsumerRingBuffer(SingleProducerSingleConsumerRingBuffer&&) = delete;
    SingleProducerSingleConsumerRingBuffer& operator=(SingleProducerSingleConsumerRingBuffer&&) = delete;

    // Producer-thread only. Constructs ValueType in-place; if full, arguments are untouched and false is returned.
    template <typename... Arguments>
        requires std::is_constructible_v<ValueType, Arguments...>
    [[nodiscard]] bool tryEmplace(Arguments&&... arguments) noexcept(
        std::is_nothrow_constructible_v<ValueType, Arguments...>) {
        std::size_t writeIndex = 0U;
        ValueType* destination = tryReserveProducerSlot(writeIndex);
        if (destination == nullptr) {
            return false;
        }
        std::construct_at(destination, std::forward<Arguments>(arguments)...);
        this->control_.producerState.producerWriteIndex.store(writeIndex + 1U, std::memory_order_release);
        return true;
    }

    [[nodiscard]] bool tryPush(const ValueType& value) noexcept(std::is_nothrow_copy_constructible_v<ValueType>)
        requires std::is_copy_constructible_v<ValueType>
    {
        return tryEmplace(value);
    }

    [[nodiscard]] bool tryPush(ValueType&& value) noexcept(std::is_nothrow_move_constructible_v<ValueType>) {
        return tryEmplace(std::move(value));
    }

    // Moves from valueInOut strictly when a slot is available; leaves valueInOut untouched when full.
    [[nodiscard]] bool tryPushMoveOnSuccess(ValueType& valueInOut) noexcept(
        std::is_nothrow_move_constructible_v<ValueType>) {
        std::size_t writeIndex = 0U;
        ValueType* destination = tryReserveProducerSlot(writeIndex);
        if (destination == nullptr) {
            return false;
        }
        std::construct_at(destination, std::move(valueInOut));
        this->control_.producerState.producerWriteIndex.store(writeIndex + 1U, std::memory_order_release);
        return true;
    }

    // Consumer-thread only. Moves out the oldest element into valueOut and advances consumerReadIndex.
    [[nodiscard]] bool tryPop(ValueType& valueOut) noexcept(std::is_nothrow_move_assignable_v<ValueType>)
        requires std::is_move_assignable_v<ValueType>
    {
        std::size_t readIndex = 0U;
        ValueType* source = tryPeekConsumerSlot(readIndex);
        if (source == nullptr) {
            return false;
        }
        const ScopedConsumeRelease guard{this, source, readIndex + 1U};
        valueOut = std::move(*source);
        return true;
    }

    // Consumer-thread only. Moves out the oldest element for move-only or non-default-constructible ValueTypes.
    [[nodiscard]] std::optional<ValueType> tryPop() noexcept(std::is_nothrow_move_constructible_v<ValueType>) {
        std::size_t readIndex = 0U;
        ValueType* source = tryPeekConsumerSlot(readIndex);
        if (source == nullptr) {
            return std::nullopt;
        }
        const ScopedConsumeRelease guard{this, source, readIndex + 1U};
        return std::optional<ValueType>(std::move(*source));
    }

    // Producer-thread only. Pushes up to inputSpan.size() elements with ONE release publish.
    [[nodiscard]] std::size_t tryPushBatch(std::span<const ValueType> inputSpan) noexcept(
        std::is_nothrow_copy_constructible_v<ValueType>)
        requires std::is_copy_constructible_v<ValueType>
    {
        if (inputSpan.empty()) {
            return 0U;
        }
        const std::size_t writeIndex = this->control_.producerState.producerWriteIndex.load(std::memory_order_relaxed);
        const std::size_t capacity = this->control_.bufferDescriptor.capacity;
        std::size_t availableSpace = capacity - (writeIndex - this->control_.producerState.cachedConsumerReadIndex);
        if (availableSpace == 0U) {
            this->control_.producerState.cachedConsumerReadIndex =
                this->control_.consumerState.consumerReadIndex.load(std::memory_order_acquire);
            availableSpace = capacity - (writeIndex - this->control_.producerState.cachedConsumerReadIndex);
            if (availableSpace == 0U) {
                return 0U;
            }
        }
        const std::size_t pushCount = std::min(availableSpace, inputSpan.size());
        const std::size_t mask = this->control_.bufferDescriptor.indexMask;
        std::size_t constructedCount = 0U;
        try {
            for (; constructedCount < pushCount; ++constructedCount) {
                std::construct_at(slotValuePointer((writeIndex + constructedCount) & mask),
                                  inputSpan[constructedCount]);
            }
        } catch (...) {
            if (constructedCount > 0U) {
                this->control_.producerState.producerWriteIndex.store(writeIndex + constructedCount,
                                                                      std::memory_order_release);
            }
            throw;
        }
        this->control_.producerState.producerWriteIndex.store(writeIndex + pushCount, std::memory_order_release);
        return pushCount;
    }

    // Consumer-thread only. Pops up to outputSpan.size() elements with ONE release update of consumerReadIndex.
    [[nodiscard]] std::size_t tryPopBatch(std::span<ValueType> outputSpan) noexcept(
        std::is_nothrow_move_assignable_v<ValueType>)
        requires std::is_move_assignable_v<ValueType>
    {
        if (outputSpan.empty()) {
            return 0U;
        }
        const std::size_t readIndex = this->control_.consumerState.consumerReadIndex.load(std::memory_order_relaxed);
        std::size_t availableCount = this->control_.consumerState.cachedProducerWriteIndex - readIndex;
        if (availableCount == 0U) {
            this->control_.consumerState.cachedProducerWriteIndex =
                this->control_.producerState.producerWriteIndex.load(std::memory_order_acquire);
            availableCount = this->control_.consumerState.cachedProducerWriteIndex - readIndex;
            if (availableCount == 0U) {
                return 0U;
            }
        }
        const std::size_t popCount = std::min(availableCount, outputSpan.size());
        const std::size_t mask = this->control_.bufferDescriptor.indexMask;
        std::size_t consumedCount = 0U;
        try {
            for (; consumedCount < popCount; ++consumedCount) {
                ValueType* source = slotValuePointer((readIndex + consumedCount) & mask);
                outputSpan[consumedCount] = std::move(*source);
                std::destroy_at(source);
            }
        } catch (...) {
            if (consumedCount > 0U) {
                this->control_.consumerState.consumerReadIndex.store(readIndex + consumedCount,
                                                                     std::memory_order_release);
            }
            throw;
        }
        this->control_.consumerState.consumerReadIndex.store(readIndex + popCount, std::memory_order_release);
        return popCount;
    }

  private:
    struct ScopedConsumeRelease final {
        SingleProducerSingleConsumerRingBuffer* owner = nullptr;
        ValueType* elementPointer = nullptr;
        std::size_t nextReadIndex = 0U;

        ~ScopedConsumeRelease() noexcept {
            std::destroy_at(elementPointer);
            owner->control_.consumerState.consumerReadIndex.store(nextReadIndex, std::memory_order_release);
        }
    };

    [[nodiscard]] ValueType* tryReserveProducerSlot(std::size_t& writeIndexOut) noexcept {
        const std::size_t writeIndex = this->control_.producerState.producerWriteIndex.load(std::memory_order_relaxed);
        const std::size_t capacity = this->control_.bufferDescriptor.capacity;
        if (writeIndex - this->control_.producerState.cachedConsumerReadIndex >= capacity) {
            this->control_.producerState.cachedConsumerReadIndex =
                this->control_.consumerState.consumerReadIndex.load(std::memory_order_acquire);
            if (writeIndex - this->control_.producerState.cachedConsumerReadIndex >= capacity) {
                return nullptr;
            }
        }
        writeIndexOut = writeIndex;
        return slotValuePointer(writeIndex & this->control_.bufferDescriptor.indexMask);
    }

    [[nodiscard]] ValueType* tryPeekConsumerSlot(std::size_t& readIndexOut) noexcept {
        const std::size_t readIndex = this->control_.consumerState.consumerReadIndex.load(std::memory_order_relaxed);
        if (readIndex == this->control_.consumerState.cachedProducerWriteIndex) {
            this->control_.consumerState.cachedProducerWriteIndex =
                this->control_.producerState.producerWriteIndex.load(std::memory_order_acquire);
            if (readIndex == this->control_.consumerState.cachedProducerWriteIndex) {
                return nullptr;
            }
        }
        readIndexOut = readIndex;
        return slotValuePointer(readIndex & this->control_.bufferDescriptor.indexMask);
    }

    [[nodiscard]] ValueType* slotValuePointer(std::size_t slotIndex) noexcept {
        return std::launder(
            reinterpret_cast<ValueType*>(this->control_.bufferDescriptor.slots[slotIndex].storage.data()));
    }

    void drainAndDestroyRemainingElements() noexcept {
        if (this->control_.bufferDescriptor.slots == nullptr) {
            return;
        }
        std::size_t readIndex = this->control_.consumerState.consumerReadIndex.load(std::memory_order_relaxed);
        const std::size_t writeIndex = this->control_.producerState.producerWriteIndex.load(std::memory_order_relaxed);
        while (readIndex != writeIndex) {
            std::destroy_at(slotValuePointer(readIndex & this->control_.bufferDescriptor.indexMask));
            ++readIndex;
        }
        this->control_.consumerState.consumerReadIndex.store(readIndex, std::memory_order_relaxed);
    }
};

} // namespace derivean::engine::concurrency
