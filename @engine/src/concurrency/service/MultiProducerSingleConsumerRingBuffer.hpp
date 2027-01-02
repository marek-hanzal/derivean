#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/fn/RingBufferStorageHelpers.hpp"
#include "concurrency/schema/RingBufferControlLayout.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <memory>
#include <new>
#include <optional>
#include <type_traits>
#include <utility>

namespace derivean::engine::concurrency {

namespace detail {

template <typename ValueType> struct alignas(cacheLineAlignmentBytes) MultiProducerRingSlot {
    std::atomic<std::size_t> sequence{0U};
    alignas(ValueType) std::array<std::byte, sizeof(ValueType)> storage{};
};

struct alignas(cacheLineAlignmentBytes) MultiProducerRingProducerState {
    std::atomic<std::size_t> producerWriteIndex{0U};
};

struct alignas(cacheLineAlignmentBytes) MultiProducerRingConsumerState {
    std::atomic<std::size_t> consumerReadIndex{0U};
};

} // namespace detail

// Bounded, zero-allocation, 128-byte-padded lock-free MPSC ring buffer (Vyukov 2010 bounded sequence-stamped queue;
// ISO C++23 N4950 [atomics.order], docs/credits.md). Producer index, consumer index, and each sequence-stamped slot
// reside on separate 128-byte Apple Silicon cache lines so concurrent producers never false-share adjacent tickets.
template <typename ValueType>
class alignas(cacheLineAlignmentBytes) MultiProducerSingleConsumerRingBuffer final
    : public detail::RingBufferControlBase<detail::MultiProducerRingSlot<ValueType>,
                                           detail::MultiProducerRingProducerState,
                                           detail::MultiProducerRingConsumerState> {
  public:
    using RingSlot = detail::MultiProducerRingSlot<ValueType>;

    static_assert(std::atomic<std::size_t>::is_always_lock_free);
    static_assert(std::is_nothrow_move_constructible_v<ValueType>,
                  "MultiProducerSingleConsumerRingBuffer requires nothrow-move-constructible ValueType so published "
                  "slots can never stall the consumer on exception");
    static_assert(sizeof(RingSlot) >= cacheLineAlignmentBytes);
    static_assert((sizeof(RingSlot) % cacheLineAlignmentBytes) == 0U);

    explicit MultiProducerSingleConsumerRingBuffer(std::size_t minimumCapacity) {
        const std::size_t capacity = detail::normalizeRingBufferCapacity(minimumCapacity);
        RingSlot* allocatedSlots = detail::allocateAlignedRingSlots<RingSlot>(capacity);
        for (std::size_t slotIndex = 0U; slotIndex < capacity; ++slotIndex) {
            std::construct_at(&allocatedSlots[slotIndex]);
            allocatedSlots[slotIndex].sequence.store(slotIndex, std::memory_order_relaxed);
        }
        this->control_.bufferDescriptor.slots = allocatedSlots;
        this->control_.bufferDescriptor.capacity = capacity;
        this->control_.bufferDescriptor.indexMask = capacity - 1U;
    }

    ~MultiProducerSingleConsumerRingBuffer() noexcept {
        drainAndDestroyRemainingElements();
        if (this->control_.bufferDescriptor.slots != nullptr) {
            for (std::size_t slotIndex = 0U; slotIndex < this->control_.bufferDescriptor.capacity; ++slotIndex) {
                std::destroy_at(&this->control_.bufferDescriptor.slots[slotIndex]);
            }
            detail::deallocateAlignedRingSlots(this->control_.bufferDescriptor.slots);
            this->control_.bufferDescriptor.slots = nullptr;
        }
    }

    MultiProducerSingleConsumerRingBuffer(const MultiProducerSingleConsumerRingBuffer&) = delete;
    MultiProducerSingleConsumerRingBuffer& operator=(const MultiProducerSingleConsumerRingBuffer&) = delete;
    MultiProducerSingleConsumerRingBuffer(MultiProducerSingleConsumerRingBuffer&&) = delete;
    MultiProducerSingleConsumerRingBuffer& operator=(MultiProducerSingleConsumerRingBuffer&&) = delete;

    // Multi-producer safe. Claims a monotonic ticket atomically and publishes ValueType with release ordering.
    // If full, returns false without consuming or modifying inputs.
    template <typename... Arguments>
        requires std::is_constructible_v<ValueType, Arguments...>
    [[nodiscard]] bool tryEmplace(Arguments&&... arguments) noexcept(
        std::is_nothrow_constructible_v<ValueType, Arguments...>) {
        if constexpr (std::is_nothrow_constructible_v<ValueType, Arguments...>) {
            std::size_t claimedTicket = 0U;
            RingSlot* claimedSlot = tryClaimProducerSlot(claimedTicket);
            if (claimedSlot == nullptr) {
                return false;
            }
            std::construct_at(slotValuePointer(*claimedSlot), std::forward<Arguments>(arguments)...);
            claimedSlot->sequence.store(claimedTicket + 1U, std::memory_order_release);
            return true;
        } else {
            // Stage potentially throwing construction before claiming a CAS ticket so an exception can never wedge
            // the consumer waiting on an unpublished sequence number.
            ValueType stagedValue(std::forward<Arguments>(arguments)...);
            return tryPush(std::move(stagedValue));
        }
    }

    [[nodiscard]] bool tryPush(const ValueType& value) noexcept(std::is_nothrow_copy_constructible_v<ValueType>)
        requires std::is_copy_constructible_v<ValueType>
    {
        return tryEmplace(value);
    }

    [[nodiscard]] bool tryPush(ValueType&& value) noexcept {
        return tryPushMoveOnSuccess(value);
    }

    // Moves from valueInOut strictly when a slot ticket is claimed; leaves valueInOut untouched when full.
    [[nodiscard]] bool tryPushMoveOnSuccess(ValueType& valueInOut) noexcept {
        std::size_t claimedTicket = 0U;
        RingSlot* claimedSlot = tryClaimProducerSlot(claimedTicket);
        if (claimedSlot == nullptr) {
            return false;
        }
        std::construct_at(slotValuePointer(*claimedSlot), std::move(valueInOut));
        claimedSlot->sequence.store(claimedTicket + 1U, std::memory_order_release);
        return true;
    }

    // Single-consumer thread only. Moves out the next FIFO item when its producer has published sequence == read + 1.
    [[nodiscard]] bool tryPop(ValueType& valueOut) noexcept(std::is_nothrow_move_assignable_v<ValueType>)
        requires std::is_move_assignable_v<ValueType>
    {
        const std::size_t readIndex = this->control_.consumerState.consumerReadIndex.load(std::memory_order_relaxed);
        RingSlot& slot = this->control_.bufferDescriptor.slots[readIndex & this->control_.bufferDescriptor.indexMask];
        const std::size_t publishedSequence = slot.sequence.load(std::memory_order_acquire);
        const std::ptrdiff_t sequenceDelta = static_cast<std::ptrdiff_t>(publishedSequence - (readIndex + 1U));
        if (sequenceDelta < 0) {
            return false;
        }
        ValueType* source = slotValuePointer(slot);
        const ScopedConsumeRelease guard{this, &slot, source, readIndex};
        valueOut = std::move(*source);
        return true;
    }

    [[nodiscard]] std::optional<ValueType> tryPop() noexcept {
        const std::size_t readIndex = this->control_.consumerState.consumerReadIndex.load(std::memory_order_relaxed);
        RingSlot& slot = this->control_.bufferDescriptor.slots[readIndex & this->control_.bufferDescriptor.indexMask];
        const std::size_t publishedSequence = slot.sequence.load(std::memory_order_acquire);
        const std::ptrdiff_t sequenceDelta = static_cast<std::ptrdiff_t>(publishedSequence - (readIndex + 1U));
        if (sequenceDelta < 0) {
            return std::nullopt;
        }
        ValueType* source = slotValuePointer(slot);
        const ScopedConsumeRelease guard{this, &slot, source, readIndex};
        return std::optional<ValueType>(std::move(*source));
    }

    [[nodiscard]] static constexpr std::size_t slotStrideBytes() noexcept {
        return sizeof(RingSlot);
    }

  private:
    struct ScopedConsumeRelease final {
        MultiProducerSingleConsumerRingBuffer* owner = nullptr;
        RingSlot* slot = nullptr;
        ValueType* elementPointer = nullptr;
        std::size_t consumedIndex = 0U;

        ~ScopedConsumeRelease() noexcept {
            std::destroy_at(elementPointer);
            slot->sequence.store(consumedIndex + owner->control_.bufferDescriptor.capacity, std::memory_order_release);
            // Producers synchronize exclusively via slot->sequence; relaxed update avoids a redundant ARM64 stlr fence.
            owner->control_.consumerState.consumerReadIndex.store(consumedIndex + 1U, std::memory_order_relaxed);
        }
    };

    [[nodiscard]] RingSlot* tryClaimProducerSlot(std::size_t& claimedTicketOut) noexcept {
        std::size_t writeIndex = this->control_.producerState.producerWriteIndex.load(std::memory_order_relaxed);
        for (;;) {
            RingSlot& candidateSlot =
                this->control_.bufferDescriptor.slots[writeIndex & this->control_.bufferDescriptor.indexMask];
            const std::size_t slotSequence = candidateSlot.sequence.load(std::memory_order_acquire);
            const std::ptrdiff_t sequenceDelta = static_cast<std::ptrdiff_t>(slotSequence - writeIndex);
            if (sequenceDelta == 0) {
                if (this->control_.producerState.producerWriteIndex.compare_exchange_weak(
                        writeIndex, writeIndex + 1U, std::memory_order_relaxed, std::memory_order_relaxed)) {
                    claimedTicketOut = writeIndex;
                    return &candidateSlot;
                }
                // compare_exchange_weak refreshed writeIndex; retry immediately without sleeping on a stale index.
            } else if (sequenceDelta < 0) {
                return nullptr;
            } else {
                pauseSpinWait();
                writeIndex = this->control_.producerState.producerWriteIndex.load(std::memory_order_relaxed);
            }
        }
    }

    [[nodiscard]] static ValueType* slotValuePointer(RingSlot& slot) noexcept {
        return std::launder(reinterpret_cast<ValueType*>(slot.storage.data()));
    }

    void drainAndDestroyRemainingElements() noexcept {
        if (this->control_.bufferDescriptor.slots == nullptr) {
            return;
        }
        std::size_t readIndex = this->control_.consumerState.consumerReadIndex.load(std::memory_order_relaxed);
        const std::size_t writeIndex = this->control_.producerState.producerWriteIndex.load(std::memory_order_relaxed);
        while (readIndex != writeIndex) {
            RingSlot& slot =
                this->control_.bufferDescriptor.slots[readIndex & this->control_.bufferDescriptor.indexMask];
            if (slot.sequence.load(std::memory_order_relaxed) == readIndex + 1U) {
                std::destroy_at(slotValuePointer(slot));
                slot.sequence.store(readIndex + this->control_.bufferDescriptor.capacity, std::memory_order_relaxed);
            }
            ++readIndex;
        }
        this->control_.consumerState.consumerReadIndex.store(readIndex, std::memory_order_relaxed);
    }
};

} // namespace derivean::engine::concurrency
