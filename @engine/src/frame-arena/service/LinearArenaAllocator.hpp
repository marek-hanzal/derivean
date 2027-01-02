#pragma once

#include "frame-arena/service/LinearBumpArena.hpp"

#include <cstddef>
#include <limits>
#include <new>
#include <type_traits>

namespace derivean::engine::frameArena {

// Zero-virtual-dispatch STL-compliant stateful allocator backed by a LinearBumpArena.
// Slab-backed buffers deallocate in O(1) as a no-op; tracked overflow heap allocations are freed cleanly on
// deallocation without leaking.
template <typename ValueType> class LinearArenaAllocator final {
  public:
    using value_type = ValueType;
    using propagate_on_container_copy_assignment = std::false_type;
    using propagate_on_container_move_assignment = std::true_type;
    using propagate_on_container_swap = std::true_type;
    using is_always_equal = std::false_type;

    explicit LinearArenaAllocator(LinearBumpArena& arena) noexcept
        : arena_(&arena), allowHeapFallbackOnOverflow_(arena.allowHeapFallbackOnOverflow()) {
    }

    LinearArenaAllocator(LinearBumpArena& arena, bool allowHeapFallbackOnOverflow) noexcept
        : arena_(&arena), allowHeapFallbackOnOverflow_(allowHeapFallbackOnOverflow) {
    }

    template <typename OtherValueType>
    explicit(false) LinearArenaAllocator(const LinearArenaAllocator<OtherValueType>& other) noexcept
        : arena_(other.arena()), allowHeapFallbackOnOverflow_(other.allowHeapFallbackOnOverflow()) {
    }

    [[nodiscard]] ValueType* allocate(std::size_t elementCount) {
        if (elementCount > std::numeric_limits<std::size_t>::max() / sizeof(ValueType)) {
            throw std::bad_array_new_length();
        }
        const std::size_t byteCount = elementCount * sizeof(ValueType);
        if (arena_ != nullptr) {
            if (void* slabPointer = arena_->tryAllocateBytes(byteCount, alignof(ValueType)); slabPointer != nullptr) {
                return static_cast<ValueType*>(slabPointer);
            }
        }
        if (!allowHeapFallbackOnOverflow_) {
            throw std::bad_alloc();
        }
        const std::size_t heapByteCount = byteCount > 0U ? byteCount : 1U;
        void* heapPointer = nullptr;
        if constexpr (alignof(ValueType) > __STDCPP_DEFAULT_NEW_ALIGNMENT__) {
            heapPointer = ::operator new(heapByteCount, std::align_val_t{alignof(ValueType)});
        } else {
            heapPointer = ::operator new(heapByteCount);
        }
        if (arena_ != nullptr) {
            arena_->recordOverflowFallback(byteCount);
        }
        return static_cast<ValueType*>(heapPointer);
    }

    void deallocate(ValueType* pointer, std::size_t /*elementCount*/) noexcept {
        const void* const rawAddress = static_cast<const void*>(pointer);
        if (rawAddress == nullptr || (arena_ != nullptr && arena_->ownsPointer(rawAddress))) {
            return;
        }
        void* const mutableAddress = static_cast<void*>(pointer);
        if constexpr (alignof(ValueType) > __STDCPP_DEFAULT_NEW_ALIGNMENT__) {
            ::operator delete(mutableAddress, std::align_val_t{alignof(ValueType)});
        } else {
            ::operator delete(mutableAddress);
        }
    }

    [[nodiscard]] LinearBumpArena* arena() const noexcept {
        return arena_;
    }

    [[nodiscard]] bool allowHeapFallbackOnOverflow() const noexcept {
        return allowHeapFallbackOnOverflow_;
    }

  private:
    LinearBumpArena* arena_ = nullptr;
    bool allowHeapFallbackOnOverflow_ = true;
};

template <typename FirstValueType, typename SecondValueType>
[[nodiscard]] bool operator==(const LinearArenaAllocator<FirstValueType>& first,
                              const LinearArenaAllocator<SecondValueType>& second) noexcept {
    return first.arena() == second.arena() &&
           first.allowHeapFallbackOnOverflow() == second.allowHeapFallbackOnOverflow();
}

} // namespace derivean::engine::frameArena
