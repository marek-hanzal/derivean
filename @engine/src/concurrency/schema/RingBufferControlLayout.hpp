#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"

#include <atomic>
#include <cstddef>
#include <type_traits>

namespace derivean::engine::concurrency::detail {

// Shared standard-layout 128-byte-separated ring-buffer control layout and read-only layout metrics reused by
// SingleProducerSingleConsumerRingBuffer and MultiProducerSingleConsumerRingBuffer with zero code duplication.
template <typename SlotType, typename ProducerStateType, typename ConsumerStateType> class RingBufferControlBase {
  public:
    [[nodiscard]] std::size_t capacity() const noexcept {
        return control_.bufferDescriptor.capacity;
    }

    [[nodiscard]] std::size_t approximateSize() const noexcept {
        const std::size_t readIndex = control_.consumerState.consumerReadIndex.load(std::memory_order_acquire);
        const std::size_t writeIndex = control_.producerState.producerWriteIndex.load(std::memory_order_acquire);
        const std::ptrdiff_t delta = static_cast<std::ptrdiff_t>(writeIndex - readIndex);
        return delta > 0 ? static_cast<std::size_t>(delta) : 0U;
    }

    [[nodiscard]] bool empty() const noexcept {
        return approximateSize() == 0U;
    }

    [[nodiscard]] static constexpr bool isLockFree() noexcept {
        return std::atomic<std::size_t>::is_always_lock_free;
    }

    [[nodiscard]] static constexpr std::size_t descriptorToProducerOffsetBytes() noexcept {
        return offsetof(ControlLayout, producerState) - offsetof(ControlLayout, bufferDescriptor);
    }

    [[nodiscard]] static constexpr std::size_t producerConsumerOffsetDistanceBytes() noexcept {
        return offsetof(ControlLayout, consumerState) - offsetof(ControlLayout, producerState);
    }

  protected:
    struct alignas(cacheLineAlignmentBytes) BufferDescriptor {
        SlotType* slots = nullptr;
        std::size_t capacity = 0U;
        std::size_t indexMask = 0U;
    };

    struct ControlLayout {
        BufferDescriptor bufferDescriptor{};
        ProducerStateType producerState{};
        ConsumerStateType consumerState{};
    };

    RingBufferControlBase() noexcept = default;
    ~RingBufferControlBase() noexcept = default;

    RingBufferControlBase(const RingBufferControlBase&) = delete;
    RingBufferControlBase& operator=(const RingBufferControlBase&) = delete;
    RingBufferControlBase(RingBufferControlBase&&) = delete;
    RingBufferControlBase& operator=(RingBufferControlBase&&) = delete;

    ControlLayout control_{};

    static_assert(std::is_standard_layout_v<ControlLayout>);
    static_assert(offsetof(ControlLayout, producerState) - offsetof(ControlLayout, bufferDescriptor) >=
                  cacheLineAlignmentBytes);
    static_assert(offsetof(ControlLayout, consumerState) - offsetof(ControlLayout, producerState) >=
                  cacheLineAlignmentBytes);
};

} // namespace derivean::engine::concurrency::detail
