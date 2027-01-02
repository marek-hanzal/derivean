#include "voronoi-sphere/construction/fn/OrderVoronoiCellsSpatially.hpp"

#include "voronoi-sphere/construction/fn/ParallelChunkDispatch.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::world::voronoiSphere {

namespace {

constexpr std::size_t orderingParallelChunkSize = 4096U;
constexpr std::uint32_t legacyMortonMaximumSubdivisionLevel = 7U;

// Bit-interleaved 3D Morton Z-order codes (Morton 1966; Raman & Wise 2008).
// Levels L1..L7 preserve the exact 30-bit (10 bits/axis) ordering for bit-identical replay;
// levels L8..L9 upgrade to 63-bit (21 bits/axis) quantization to avoid multi-cell bucket collisions.
inline std::uint32_t expandBits10To30(std::uint32_t value) noexcept {
    value = (value | (value << 16U)) & 0x030000FFU;
    value = (value | (value << 8U)) & 0x0300F00FU;
    value = (value | (value << 4U)) & 0x030C30C3U;
    value = (value | (value << 2U)) & 0x09249249U;
    return value;
}

inline std::uint32_t computeUnitDirectionMortonCode30(const core::Vector3Double& unitDirection) noexcept {
    const auto quantizeCoordinate = [](double coordinate) noexcept -> std::uint32_t {
        const double normalized = std::clamp((coordinate + 1.0) * 0.5, 0.0, 1.0);
        return static_cast<std::uint32_t>(normalized * 1023.0);
    };
    const std::uint32_t quantizedX = quantizeCoordinate(unitDirection.coordinateX);
    const std::uint32_t quantizedY = quantizeCoordinate(unitDirection.coordinateY);
    const std::uint32_t quantizedZ = quantizeCoordinate(unitDirection.coordinateZ);
    return (expandBits10To30(quantizedX) << 2U) | (expandBits10To30(quantizedY) << 1U) | expandBits10To30(quantizedZ);
}

inline std::uint64_t expandBits21To63(std::uint64_t value) noexcept {
    value &= 0x1FFFFFULL;
    value = (value | (value << 32U)) & 0x001F00000000FFFFULL;
    value = (value | (value << 16U)) & 0x001F0000FF0000FFULL;
    value = (value | (value << 8U)) & 0x100F00F00F00F00FULL;
    value = (value | (value << 4U)) & 0x10C30C30C30C30C3ULL;
    value = (value | (value << 2U)) & 0x1249249249249249ULL;
    return value;
}

inline std::uint64_t computeUnitDirectionMortonCode63(const core::Vector3Double& unitDirection) noexcept {
    const auto quantizeCoordinate = [](double coordinate) noexcept -> std::uint64_t {
        const double normalized = std::clamp((coordinate + 1.0) * 0.5, 0.0, 1.0);
        return static_cast<std::uint64_t>(normalized * 2097151.0);
    };
    const std::uint64_t quantizedX = quantizeCoordinate(unitDirection.coordinateX);
    const std::uint64_t quantizedY = quantizeCoordinate(unitDirection.coordinateY);
    const std::uint64_t quantizedZ = quantizeCoordinate(unitDirection.coordinateZ);
    return (expandBits21To63(quantizedX) << 2U) | (expandBits21To63(quantizedY) << 1U) | expandBits21To63(quantizedZ);
}

template <typename CodeType> struct CellMortonEntry {
    CodeType mortonCode = 0U;
    std::uint32_t oldCellIndex = 0U;
};

template <typename CodeType, std::uint32_t radixBits, std::uint32_t passCount>
void stableRadixSortMortonEntries(std::vector<CellMortonEntry<CodeType>>& entries) {
    constexpr std::size_t bucketCount = std::size_t{1U} << radixBits;
    constexpr std::uint64_t bucketMask = bucketCount - 1U;
    std::vector<CellMortonEntry<CodeType>> scratchEntries(entries.size());
    std::array<std::uint32_t, bucketCount> bucketOffsets{};

    for (std::uint32_t passIndex = 0U; passIndex < passCount; ++passIndex) {
        const std::uint32_t bitShift = passIndex * radixBits;
        bucketOffsets.fill(0U);
        for (const auto& entry : entries) {
            const auto bucketIndex =
                static_cast<std::size_t>((static_cast<std::uint64_t>(entry.mortonCode) >> bitShift) & bucketMask);
            ++bucketOffsets[bucketIndex];
        }
        std::uint32_t runningOffset = 0U;
        for (std::uint32_t& count : bucketOffsets) {
            const std::uint32_t bucketSize = count;
            count = runningOffset;
            runningOffset += bucketSize;
        }
        for (const auto& entry : entries) {
            const auto bucketIndex =
                static_cast<std::size_t>((static_cast<std::uint64_t>(entry.mortonCode) >> bitShift) & bucketMask);
            scratchEntries[bucketOffsets[bucketIndex]++] = entry;
        }
        entries.swap(scratchEntries);
    }
}

template <typename CodeType, std::uint32_t radixBits, std::uint32_t passCount, typename CodeFunction>
std::vector<std::uint32_t> buildSortedCellOrder(const std::vector<core::Vector3Double>& cellDirections,
                                                CodeFunction computeCode, core::WorkQueue* workQueue) {
    const std::size_t totalCellCount = cellDirections.size();
    std::vector<CellMortonEntry<CodeType>> entries(totalCellCount);
    runParallelIndexChunks(workQueue, totalCellCount, orderingParallelChunkSize,
                           [&](std::size_t beginIndex, std::size_t endIndex) {
                               for (std::size_t cellSlot = beginIndex; cellSlot < endIndex; ++cellSlot) {
                                   entries[cellSlot] = CellMortonEntry<CodeType>{
                                       .mortonCode = computeCode(cellDirections[cellSlot]),
                                       .oldCellIndex = static_cast<std::uint32_t>(cellSlot),
                                   };
                               }
                           });

    // Input starts in ascending oldCellIndex order, so stable radix passes preserve deterministic tie-breaking.
    stableRadixSortMortonEntries<CodeType, radixBits, passCount>(entries);

    std::vector<std::uint32_t> sortedOldCellOrder(totalCellCount);
    runParallelIndexChunks(workQueue, totalCellCount, orderingParallelChunkSize,
                           [&](std::size_t beginIndex, std::size_t endIndex) {
                               for (std::size_t newCellIndex = beginIndex; newCellIndex < endIndex; ++newCellIndex) {
                                   sortedOldCellOrder[newCellIndex] = entries[newCellIndex].oldCellIndex;
                               }
                           });
    return sortedOldCellOrder;
}

} // namespace

void orderVoronoiCellsSpatially(VoronoiSphereGrid& grid,
                                std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTriangles,
                                core::WorkQueue* workQueue) {
    const std::vector<std::uint32_t> sortedOldCellOrder =
        grid.subdivisionLevel <= legacyMortonMaximumSubdivisionLevel
            ? buildSortedCellOrder<std::uint32_t, 10U, 3U>(grid.cellDirections, computeUnitDirectionMortonCode30,
                                                           workQueue)
            : buildSortedCellOrder<std::uint64_t, 11U, 6U>(grid.cellDirections, computeUnitDirectionMortonCode63,
                                                           workQueue);

    std::vector<std::uint32_t> oldToNewCellIndex(grid.totalCellCount);
    std::vector<core::Vector3Double> reorderedDirections(grid.totalCellCount);
    std::vector<std::uint8_t> reorderedPolygonCounts(grid.totalCellCount);
    std::vector<std::array<std::uint32_t, 6>> reorderedIncidentTriangles(grid.totalCellCount);

    runParallelIndexChunks(workQueue, grid.totalCellCount, orderingParallelChunkSize,
                           [&](std::size_t beginIndex, std::size_t endIndex) {
                               for (std::size_t newCellSlot = beginIndex; newCellSlot < endIndex; ++newCellSlot) {
                                   const auto newCellIndex = static_cast<std::uint32_t>(newCellSlot);
                                   const std::uint32_t oldCellIndex = sortedOldCellOrder[newCellIndex];
                                   oldToNewCellIndex[oldCellIndex] = newCellIndex;
                                   reorderedDirections[newCellIndex] = grid.cellDirections[oldCellIndex];
                                   reorderedPolygonCounts[newCellIndex] = grid.cellPolygonVertexCounts[oldCellIndex];
                                   reorderedIncidentTriangles[newCellIndex] = orderedIncidentTriangles[oldCellIndex];
                               }
                           });

    grid.cellDirections.swap(reorderedDirections);
    grid.cellPolygonVertexCounts.swap(reorderedPolygonCounts);
    orderedIncidentTriangles.swap(reorderedIncidentTriangles);

    runParallelIndexChunks(
        workQueue, grid.triangles.size(), orderingParallelChunkSize, [&](std::size_t beginIndex, std::size_t endIndex) {
            for (std::size_t triangleSlot = beginIndex; triangleSlot < endIndex; ++triangleSlot) {
                DelaunayTriangle& triangle = grid.triangles[triangleSlot];
                for (std::uint32_t cornerSlot = 0; cornerSlot < 3U; ++cornerSlot) {
                    triangle.vertexIndices[cornerSlot] = oldToNewCellIndex[triangle.vertexIndices[cornerSlot]];
                }
            }
        });
}

} // namespace derivean::world::voronoiSphere
