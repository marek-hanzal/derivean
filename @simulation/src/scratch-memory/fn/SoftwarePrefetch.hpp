#pragma once

// Portable CPU software cache-line prefetch hints for irregular/indirect memory gathers across ARM64 (Apple Silicon
// PRFM PLDL1KEEP / PLDL1STRM / PSTL1KEEP / PSTL1STRM) and x86-64 (PREFETCHT0 / PREFETCHNTA / PREFETCHW).
// See docs/credits.md: ARM Architecture Reference Manual (DDI 0487), Intel 64 and IA-32 Architectures Optimization
// Reference Manual, and AMD Software Optimization Guide.

#if defined(_MSC_VER) && !defined(__clang__) && !defined(__GNUC__)
#include <intrin.h>
#if defined(_M_IX86) || defined(_M_X64)
#include <xmmintrin.h>
#endif
#endif

#include <cstddef>

namespace derivean::simulation::scratchMemory {

// Prefetches the cache line containing memoryAddress for upcoming reads with high temporal locality
// (ARM64: PRFM PLDL1KEEP; x86-64: PREFETCHT0).
inline void prefetchReadHighLocality(const void* memoryAddress) noexcept {
#if defined(__clang__) || defined(__GNUC__)
    __builtin_prefetch(memoryAddress, 0, 3);
#elif defined(_MSC_VER) && (defined(_M_IX86) || defined(_M_X64))
    _mm_prefetch(static_cast<const char*>(memoryAddress), _MM_HINT_T0);
#elif defined(_MSC_VER) && defined(_M_ARM64)
    __prefetch(memoryAddress);
#else
    static_cast<void>(memoryAddress);
#endif
}

// Prefetches the cache line containing memoryAddress for single-use streaming reads with minimal cache pollution
// (ARM64: PRFM PLDL1STRM; x86-64: PREFETCHNTA).
inline void prefetchReadLowLocality(const void* memoryAddress) noexcept {
#if defined(__clang__) || defined(__GNUC__)
    __builtin_prefetch(memoryAddress, 0, 0);
#elif defined(_MSC_VER) && (defined(_M_IX86) || defined(_M_X64))
    _mm_prefetch(static_cast<const char*>(memoryAddress), _MM_HINT_NTA);
#elif defined(_MSC_VER) && defined(_M_ARM64)
    __prefetch(memoryAddress);
#else
    static_cast<void>(memoryAddress);
#endif
}

// Prefetches the cache line containing memoryAddress in exclusive/modified intent for upcoming writes with high
// temporal locality (ARM64: PRFM PSTL1KEEP; x86-64: PREFETCHW / PREFETCHT0).
inline void prefetchWrite(void* memoryAddress) noexcept {
#if defined(__clang__) || defined(__GNUC__)
    __builtin_prefetch(memoryAddress, 1, 3);
#elif defined(_MSC_VER) && (defined(_M_IX86) || defined(_M_X64))
    _m_prefetchw(memoryAddress);
#elif defined(_MSC_VER) && defined(_M_ARM64)
    __prefetch(memoryAddress);
#else
    static_cast<void>(memoryAddress);
#endif
}

// Prefetches the cache line containing memoryAddress for single-use streaming writes with minimal cache pollution
// (ARM64: PRFM PSTL1STRM; x86-64: PREFETCHNTA).
inline void prefetchWriteLowLocality(void* memoryAddress) noexcept {
#if defined(__clang__) || defined(__GNUC__)
    __builtin_prefetch(memoryAddress, 1, 0);
#elif defined(_MSC_VER) && (defined(_M_IX86) || defined(_M_X64))
    _mm_prefetch(static_cast<const char*>(memoryAddress), _MM_HINT_NTA);
#elif defined(_MSC_VER) && defined(_M_ARM64)
    __prefetch(memoryAddress);
#else
    static_cast<void>(memoryAddress);
#endif
}

// Prefetches cache lines for an indirect index slice into one or more large arrays (> L2) with low temporal locality
// (ARM64: PRFM PLDL1STRM; x86-64: PREFETCHNTA), hiding DRAM/SLC gather latency without evicting hot working-set data.
template <typename IndexType, typename... ElementTypes>
inline void prefetchIndexedElementsLowLocality(const IndexType* indexArray, std::size_t indexCount,
                                               const ElementTypes*... elementArrays) noexcept {
    for (std::size_t slotIndex = 0U; slotIndex < indexCount; ++slotIndex) {
        const std::size_t elementIndex = static_cast<std::size_t>(indexArray[slotIndex]);
        (prefetchReadLowLocality(elementArrays + elementIndex), ...);
    }
}

// Bounds-checked lookahead helper prefetching the indirect element slice for row (currentRowIndex + lookaheadDistance)
// when still inside [0, endRowIndex).
template <typename IndexRowsType, typename RowCountsType, typename... ElementTypes>
inline void prefetchIndexedRowLookaheadLowLocality(const IndexRowsType& indexRows, const RowCountsType& rowCounts,
                                                   std::size_t currentRowIndex, std::size_t endRowIndex,
                                                   std::size_t lookaheadDistance,
                                                   const ElementTypes*... elementArrays) noexcept {
    const std::size_t lookaheadRowIndex = currentRowIndex + lookaheadDistance;
    if (lookaheadRowIndex < endRowIndex) {
        prefetchIndexedElementsLowLocality(indexRows[lookaheadRowIndex].data(), rowCounts[lookaheadRowIndex],
                                           elementArrays...);
    }
}

} // namespace derivean::simulation::scratchMemory
