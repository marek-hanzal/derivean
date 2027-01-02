// Portable C++23 compiler assumption, pointer alignment, and unreachable-path primitives wrapping [[assume(...)]],
// std::assume_aligned, and std::unreachable() with zero clang-tidy warnings across Clang/Apple Clang/MSVC.
// Credits: Fog (2024) Optimizing Software in C++ (docs/credits.md).
#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>

namespace derivean::engine::branchlessMath {

#if defined(__clang__) || defined(__GNUC__)
#define DERIVEAN_ALWAYS_INLINE [[gnu::always_inline]] inline
#elif defined(_MSC_VER)
#define DERIVEAN_ALWAYS_INLINE __forceinline
#else
#define DERIVEAN_ALWAYS_INLINE inline
#endif

// Communicates a provably-true invariant to the optimizer without evaluating side effects at runtime.
// Callers MUST guarantee condition is strictly true on every reachable execution path.
DERIVEAN_ALWAYS_INLINE constexpr void assumeCondition(bool condition) noexcept {
    [[assume(condition)]];
}

// Communicates that a 32-bit unsigned extent or stride is a non-zero power of two, enabling shift/mask lowering.
DERIVEAN_ALWAYS_INLINE constexpr void assumePowerOfTwoUint32(std::uint32_t value) noexcept {
    [[assume(value > 0U && ((value & (value - 1U)) == 0U))]];
}

// Communicates that a 64-bit size extent or stride is a non-zero power of two.
DERIVEAN_ALWAYS_INLINE constexpr void assumePowerOfTwoSize(std::size_t value) noexcept {
    [[assume(value > 0U && ((value & (value - 1U)) == 0U))]];
}

// Communicates that index lies strictly inside [0, count), allowing bounds-check and loop-tail simplification.
DERIVEAN_ALWAYS_INLINE constexpr void assumeIndexInBounds(std::size_t index, std::size_t count) noexcept {
    [[assume(index < count)]];
}

// Communicates guaranteed byte alignment for SIMD/Highway loads and stores.
template <std::size_t AlignmentBytes, typename ElementType>
[[nodiscard]] DERIVEAN_ALWAYS_INLINE constexpr ElementType* assumeAlignedPointer(ElementType* pointer) noexcept {
    static_assert(std::has_single_bit(AlignmentBytes), "assumeAlignedPointer requires a power-of-two byte alignment.");
    return std::assume_aligned<AlignmentBytes>(pointer);
}

template <std::size_t AlignmentBytes, typename ElementType>
[[nodiscard]] DERIVEAN_ALWAYS_INLINE constexpr const ElementType* assumeAlignedPointer(
    const ElementType* pointer) noexcept {
    static_assert(std::has_single_bit(AlignmentBytes), "assumeAlignedPointer requires a power-of-two byte alignment.");
    return std::assume_aligned<AlignmentBytes>(pointer);
}

// Marks provably unreachable control flow (e.g. after exhaustive enum switches) using C++23 std::unreachable().
[[noreturn]] DERIVEAN_ALWAYS_INLINE void markUnreachable() noexcept {
    std::unreachable();
}

#undef DERIVEAN_ALWAYS_INLINE

} // namespace derivean::engine::branchlessMath
