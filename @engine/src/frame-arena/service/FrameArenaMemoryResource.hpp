#pragma once

#include "frame-arena/service/LinearBumpArena.hpp"

#include <cstddef>
#include <memory_resource>
#include <new>

namespace derivean::engine::frameArena {

// ISO C++23 std::pmr::memory_resource adapter (Halpern / P0220R1) backed by a LinearBumpArena.
// Slab-owned pointers deallocate in O(1) as a no-op; optional tracked heap overflow allocations free cleanly on
// deallocation with zero memory leaks.
class FrameArenaMemoryResource final : public std::pmr::memory_resource {
  public:
    explicit FrameArenaMemoryResource(LinearBumpArena& arena) noexcept
        : arena_(&arena), allowHeapFallbackOnOverflow_(arena.allowHeapFallbackOnOverflow()) {
    }

    FrameArenaMemoryResource(LinearBumpArena& arena, bool allowHeapFallbackOnOverflow) noexcept
        : arena_(&arena), allowHeapFallbackOnOverflow_(allowHeapFallbackOnOverflow) {
    }

    [[nodiscard]] LinearBumpArena* arena() const noexcept {
        return arena_;
    }

    [[nodiscard]] bool allowHeapFallbackOnOverflow() const noexcept {
        return allowHeapFallbackOnOverflow_;
    }

  private:
    void* do_allocate(std::size_t byteCount, std::size_t alignmentBytes) override {
        if (arena_ != nullptr) {
            if (void* slabPointer = arena_->tryAllocateBytes(byteCount, alignmentBytes); slabPointer != nullptr) {
                return slabPointer;
            }
        }
        if (!allowHeapFallbackOnOverflow_) {
            throw std::bad_alloc();
        }
        void* heapPointer = std::pmr::new_delete_resource()->allocate(byteCount, alignmentBytes);
        if (arena_ != nullptr) {
            arena_->recordOverflowFallback(byteCount);
        }
        return heapPointer;
    }

    void do_deallocate(void* pointer, std::size_t byteCount, std::size_t alignmentBytes) override {
        if (pointer == nullptr || (arena_ != nullptr && arena_->ownsPointer(pointer))) {
            return;
        }
        std::pmr::new_delete_resource()->deallocate(pointer, byteCount, alignmentBytes);
    }

    [[nodiscard]] bool do_is_equal(const std::pmr::memory_resource& other) const noexcept override {
        if (this == &other) {
            return true;
        }
        const auto* otherResource = dynamic_cast<const FrameArenaMemoryResource*>(&other);
        return otherResource != nullptr && arena_ == otherResource->arena_ &&
               allowHeapFallbackOnOverflow_ == otherResource->allowHeapFallbackOnOverflow_;
    }

    LinearBumpArena* arena_ = nullptr;
    bool allowHeapFallbackOnOverflow_ = true;
};

} // namespace derivean::engine::frameArena
