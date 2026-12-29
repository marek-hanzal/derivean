#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::archetypeFluid::detail {

struct StaticFluidStitchedIndexTable {
    std::vector<std::uint16_t> paddedIndices;
    std::array<FluidStitchedIndexRange, archetypeFluidCoarseEdgeVariantCount> variantRanges{};
};

[[nodiscard]] constexpr std::size_t fluidGridSlotIndex(std::uint32_t eastIndex, std::uint32_t southIndex) noexcept {
    return static_cast<std::size_t>(southIndex) * static_cast<std::size_t>(archetypeFluidGridPointsPerSide) +
           static_cast<std::size_t>(eastIndex);
}

// Clockwise 64-vertex outer perimeter ring index (289..352) sharing the 4 corner bottom skirt vertices seamlessly:
// North (0..15), East (16..31), South (32..47), West (48..63).
[[nodiscard]] constexpr std::uint32_t fluidPerimeterSkirtVertexIndex(std::uint32_t eastIndex,
                                                                     std::uint32_t southIndex) noexcept {
    constexpr std::uint32_t lastIndex = archetypeFluidCellsPerSide;
    constexpr std::uint32_t baseOffset = archetypeFluidSurfaceVertexCountPerTile;
    if (southIndex == 0U) {
        return baseOffset + eastIndex;
    }
    if (eastIndex == lastIndex) {
        return baseOffset + lastIndex + southIndex;
    }
    if (southIndex == lastIndex) {
        return baseOffset + 2U * lastIndex + (lastIndex - eastIndex);
    }
    return baseOffset + 3U * lastIndex + (lastIndex - southIndex);
}

[[nodiscard]] constexpr std::size_t fluidPerimeterSkirtTopGridSlot(std::uint32_t skirtOffset) noexcept {
    constexpr std::uint32_t edgeCells = archetypeFluidCellsPerSide;
    if (skirtOffset < edgeCells) {
        return fluidGridSlotIndex(skirtOffset, 0U);
    }
    if (skirtOffset < 2U * edgeCells) {
        return fluidGridSlotIndex(edgeCells, skirtOffset - edgeCells);
    }
    if (skirtOffset < 3U * edgeCells) {
        return fluidGridSlotIndex(edgeCells - (skirtOffset - 2U * edgeCells), edgeCells);
    }
    return fluidGridSlotIndex(0U, edgeCells - (skirtOffset - 3U * edgeCells));
}

// Emits crack-free 2x2 macro-cell fan triangulation plus matching outward-facing downward perimeter skirt quads
// (honoring 2:1 edge stitching with zero T-junctions across all 16 coarseEdgesMask variants).
inline void appendStitchedFluidVariantIndices(std::uint8_t coarseEdgesMask, std::vector<std::uint16_t>& indicesOut) {
    const auto appendTriangle = [&](std::uint32_t vertexZero, std::uint32_t vertexOne, std::uint32_t vertexTwo) {
        indicesOut.push_back(static_cast<std::uint16_t>(vertexZero));
        indicesOut.push_back(static_cast<std::uint16_t>(vertexOne));
        indicesOut.push_back(static_cast<std::uint16_t>(vertexTwo));
    };

    const bool stitchWest = (coarseEdgesMask & engine::surfaceExplorer::westCoarseEdge) != 0U;
    const bool stitchEast = (coarseEdgesMask & engine::surfaceExplorer::eastCoarseEdge) != 0U;
    const bool stitchNorth = (coarseEdgesMask & engine::surfaceExplorer::northCoarseEdge) != 0U;
    const bool stitchSouth = (coarseEdgesMask & engine::surfaceExplorer::southCoarseEdge) != 0U;

    for (std::uint32_t macroSouth = 0U; macroSouth < archetypeFluidMacroCellsPerSide; ++macroSouth) {
        const std::uint32_t southZero = macroSouth * 2U;
        const std::uint32_t southMiddle = southZero + 1U;
        const std::uint32_t southTwo = southZero + 2U;
        for (std::uint32_t macroEast = 0U; macroEast < archetypeFluidMacroCellsPerSide; ++macroEast) {
            const std::uint32_t eastZero = macroEast * 2U;
            const std::uint32_t eastMiddle = eastZero + 1U;
            const std::uint32_t eastTwo = eastZero + 2U;

            const auto center = static_cast<std::uint32_t>(fluidGridSlotIndex(eastMiddle, southMiddle));
            const auto northWest = static_cast<std::uint32_t>(fluidGridSlotIndex(eastZero, southZero));
            const auto northMiddle = static_cast<std::uint32_t>(fluidGridSlotIndex(eastMiddle, southZero));
            const auto northEast = static_cast<std::uint32_t>(fluidGridSlotIndex(eastTwo, southZero));
            const auto eastBorderMiddle = static_cast<std::uint32_t>(fluidGridSlotIndex(eastTwo, southMiddle));
            const auto southEast = static_cast<std::uint32_t>(fluidGridSlotIndex(eastTwo, southTwo));
            const auto southBorderMiddle = static_cast<std::uint32_t>(fluidGridSlotIndex(eastMiddle, southTwo));
            const auto southWest = static_cast<std::uint32_t>(fluidGridSlotIndex(eastZero, southTwo));
            const auto westBorderMiddle = static_cast<std::uint32_t>(fluidGridSlotIndex(eastZero, southMiddle));

            if (macroSouth == 0U && stitchNorth) {
                appendTriangle(northWest, center, northEast);
            } else {
                appendTriangle(northWest, center, northMiddle);
                appendTriangle(northMiddle, center, northEast);
            }
            if (macroEast + 1U == archetypeFluidMacroCellsPerSide && stitchEast) {
                appendTriangle(northEast, center, southEast);
            } else {
                appendTriangle(northEast, center, eastBorderMiddle);
                appendTriangle(eastBorderMiddle, center, southEast);
            }
            if (macroSouth + 1U == archetypeFluidMacroCellsPerSide && stitchSouth) {
                appendTriangle(southEast, center, southWest);
            } else {
                appendTriangle(southEast, center, southBorderMiddle);
                appendTriangle(southBorderMiddle, center, southWest);
            }
            if (macroEast == 0U && stitchWest) {
                appendTriangle(southWest, center, northWest);
            } else {
                appendTriangle(southWest, center, westBorderMiddle);
                appendTriangle(westBorderMiddle, center, northWest);
            }
        }
    }

    const auto appendPerimeterEdgeSkirt = [&](std::uint32_t startEast, std::uint32_t startSouth, std::int32_t stepEast,
                                              std::int32_t stepSouth, bool coarseEdge) {
        const std::uint32_t stride = coarseEdge ? 2U : 1U;
        for (std::uint32_t step = 0U; step < archetypeFluidCellsPerSide; step += stride) {
            const auto firstEast = static_cast<std::uint32_t>(static_cast<std::int32_t>(startEast) +
                                                              static_cast<std::int32_t>(step) * stepEast);
            const auto firstSouth = static_cast<std::uint32_t>(static_cast<std::int32_t>(startSouth) +
                                                               static_cast<std::int32_t>(step) * stepSouth);
            const auto secondEast = static_cast<std::uint32_t>(static_cast<std::int32_t>(startEast) +
                                                               static_cast<std::int32_t>(step + stride) * stepEast);
            const auto secondSouth = static_cast<std::uint32_t>(static_cast<std::int32_t>(startSouth) +
                                                                static_cast<std::int32_t>(step + stride) * stepSouth);
            const auto topFirst = static_cast<std::uint32_t>(fluidGridSlotIndex(firstEast, firstSouth));
            const auto topSecond = static_cast<std::uint32_t>(fluidGridSlotIndex(secondEast, secondSouth));
            const std::uint32_t bottomFirst = fluidPerimeterSkirtVertexIndex(firstEast, firstSouth);
            const std::uint32_t bottomSecond = fluidPerimeterSkirtVertexIndex(secondEast, secondSouth);
            appendTriangle(topFirst, topSecond, bottomFirst);
            appendTriangle(topSecond, bottomSecond, bottomFirst);
        }
    };
    constexpr std::uint32_t lastPoint = archetypeFluidCellsPerSide;
    appendPerimeterEdgeSkirt(0U, 0U, 1, 0, stitchNorth);
    appendPerimeterEdgeSkirt(lastPoint, 0U, 0, 1, stitchEast);
    appendPerimeterEdgeSkirt(lastPoint, lastPoint, -1, 0, stitchSouth);
    appendPerimeterEdgeSkirt(0U, lastPoint, 0, -1, stitchWest);
}

[[nodiscard]] inline StaticFluidStitchedIndexTable buildStaticFluidStitchedIndexTable() {
    StaticFluidStitchedIndexTable table{};
    table.paddedIndices.reserve(archetypeFluidCoarseEdgeVariantCount * archetypeFluidMaximumIndexCountPerTile);
    for (std::uint32_t variantMask = 0U; variantMask < archetypeFluidCoarseEdgeVariantCount; ++variantMask) {
        const auto firstIndex = static_cast<std::uint32_t>(table.paddedIndices.size());
        appendStitchedFluidVariantIndices(static_cast<std::uint8_t>(variantMask), table.paddedIndices);
        const auto indexCount = static_cast<std::uint32_t>(table.paddedIndices.size()) - firstIndex;
        table.variantRanges[variantMask] = FluidStitchedIndexRange{firstIndex, indexCount};
        if ((table.paddedIndices.size() & 1U) != 0U) {
            table.paddedIndices.push_back(0U);
        }
    }
    return table;
}

} // namespace derivean::render::archetypeFluid::detail
