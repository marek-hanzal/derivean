#pragma once

#include <cstddef>
#include <limits>
#include <new>
#include <vector>

namespace derivean::simulation::scratchMemory {

inline constexpr std::size_t cacheLineAlignmentBytes = 64U;

// Stateless 64-byte cache-line-aligned allocator for Structure-of-Arrays buffers read and written by Highway SIMD
// kernels across ARM NEON (macOS arm64) and AVX2/AVX-512 (Windows x64) without cross-line split penalties.
template <typename ElementType> struct CacheLineAlignedAllocator {
    using value_type = ElementType;

    static constexpr std::size_t alignmentBytes =
        alignof(ElementType) > cacheLineAlignmentBytes ? alignof(ElementType) : cacheLineAlignmentBytes;

    constexpr CacheLineAlignedAllocator() noexcept = default;

    template <typename OtherElementType>
    constexpr CacheLineAlignedAllocator(const CacheLineAlignedAllocator<OtherElementType>&) noexcept {
    }

    [[nodiscard]] ElementType* allocate(std::size_t elementCount) const {
        if (elementCount == 0U) {
            return nullptr;
        }
        if (elementCount > (std::numeric_limits<std::size_t>::max() / sizeof(ElementType))) {
            throw std::bad_array_new_length();
        }
        const std::size_t byteCount = elementCount * sizeof(ElementType);
        return static_cast<ElementType*>(::operator new(byteCount, std::align_val_t{alignmentBytes}));
    }

    void deallocate(ElementType* pointer, std::size_t) const noexcept {
        if (pointer != nullptr) {
            ::operator delete(pointer, std::align_val_t{alignmentBytes});
        }
    }

    template <typename OtherElementType>
    [[nodiscard]] constexpr bool operator==(const CacheLineAlignedAllocator<OtherElementType>&) const noexcept {
        return true;
    }
};

template <typename ElementType>
using CacheLineAlignedVector = std::vector<ElementType, CacheLineAlignedAllocator<ElementType>>;

} // namespace derivean::simulation::scratchMemory
