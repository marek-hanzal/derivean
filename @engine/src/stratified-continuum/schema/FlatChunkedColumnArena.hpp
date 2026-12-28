#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

inline constexpr std::size_t deterministicChunkColumns = 256U;

[[nodiscard]] inline std::size_t computeDeterministicColumnChunkCount(std::size_t columnCount) noexcept {
    return (columnCount + deterministicChunkColumns - 1U) / deterministicChunkColumns;
}

// Reusable 256-column chunked CSR staging arena: zero per-column heap allocations, zero empty-slot
// padding overhead, lock-free disjoint-chunk parallel appends, and O(chunkCount) reset cost.
template <typename ElementType> struct FlatChunkedColumnArena {
    std::vector<std::vector<ElementType>> chunkElements{};
    std::vector<std::uint32_t> columnElementCounts{};
    std::size_t activeColumnCount = 0U;
    std::size_t activeChunkCount = 0U;

    void resetForColumns(std::size_t columnCount) {
        activeColumnCount = columnCount;
        activeChunkCount = computeDeterministicColumnChunkCount(columnCount);
        if (chunkElements.size() < activeChunkCount) {
            chunkElements.resize(activeChunkCount);
        }
        for (std::size_t chunkIndex = 0U; chunkIndex < activeChunkCount; ++chunkIndex) {
            chunkElements[chunkIndex].clear();
        }
        columnElementCounts.resize(columnCount);
    }

    void appendColumnElements(std::size_t chunkIndex, std::size_t columnIndex, std::span<const ElementType> elements) {
        columnElementCounts[columnIndex] = static_cast<std::uint32_t>(elements.size());
        auto& destination = chunkElements[chunkIndex];
        destination.insert(destination.end(), elements.begin(), elements.end());
    }
};

// Reusable 256-column chunked sparse event lists preserving exact ascending columnIndex order
// with O(chunkCount) reset and zero memory wasted on empty columns.
template <typename ElementType> struct FlatChunkedColumnEvents {
    std::vector<std::vector<ElementType>> chunkEvents{};
    std::size_t activeChunkCount = 0U;

    void resetForColumns(std::size_t columnCount) {
        activeChunkCount = computeDeterministicColumnChunkCount(columnCount);
        if (chunkEvents.size() < activeChunkCount) {
            chunkEvents.resize(activeChunkCount);
        }
        for (std::size_t chunkIndex = 0U; chunkIndex < activeChunkCount; ++chunkIndex) {
            chunkEvents[chunkIndex].clear();
        }
    }
};

} // namespace derivean::engine::stratifiedContinuum
