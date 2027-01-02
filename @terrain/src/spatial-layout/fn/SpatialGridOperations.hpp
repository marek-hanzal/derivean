#pragma once

#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "spatial-layout/fn/CompactMorton3D.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/MortonCode3D.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"
#include "spatial-layout/schema/MortonGrid2D.hpp"
#include "spatial-layout/schema/MortonGrid3D.hpp"
#include "spatial-layout/schema/TiledGrid2D.hpp"

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>

namespace derivean::terrain::spatialLayout {

template <typename ElementType>
inline void initializeMortonGrid2D(MortonGrid2D<ElementType>& grid, std::uint32_t sideDimension,
                                   const ElementType& fillValue = ElementType{}) {
    if (!std::has_single_bit(sideDimension) || sideDimension > mortonGrid2DMaximumSideDimension) {
        grid.sideDimension = 0U;
        grid.coordinateMask = 0U;
        grid.mortonCodeMask = 0U;
        grid.cells.clear();
        return;
    }
    const std::uint32_t cellCount = sideDimension * sideDimension;
    grid.sideDimension = sideDimension;
    grid.coordinateMask = sideDimension - 1U;
    grid.mortonCodeMask = cellCount - 1U;
    grid.cells.assign(cellCount, fillValue);
}

template <typename ElementType>
[[nodiscard]] inline const ElementType& readMortonGrid2D(const MortonGrid2D<ElementType>& grid,
                                                         std::uint32_t coordinateX,
                                                         std::uint32_t coordinateY) noexcept {
    return grid.cells[encodeMorton2D(coordinateX, coordinateY)];
}

template <typename ElementType>
inline void writeMortonGrid2D(MortonGrid2D<ElementType>& grid, std::uint32_t coordinateX, std::uint32_t coordinateY,
                              const ElementType& value) noexcept {
    grid.cells[encodeMorton2D(coordinateX, coordinateY)] = value;
}

namespace detail {

template <bool ToMorton, typename ElementType>
inline void copyRowMajorAndMorton2D(std::span<const ElementType> source, std::span<ElementType> destination,
                                    std::uint32_t sideDimension) noexcept {
    if (sideDimension == 0U || !std::has_single_bit(sideDimension)) {
        return;
    }
    engine::branchlessMath::assumePowerOfTwoUint32(sideDimension);
    for (std::uint32_t rowIndex = 0U; rowIndex < sideDimension; ++rowIndex) {
        const std::uint32_t mortonRowBits = encodeMorton2DShiftedY(rowIndex);
        const std::size_t rowBaseOffset = static_cast<std::size_t>(rowIndex) * static_cast<std::size_t>(sideDimension);
        std::uint32_t mortonColumnBits = 0U;
        for (std::uint32_t columnIndex = 0U; columnIndex < sideDimension; ++columnIndex) {
            const std::size_t linearIndex = rowBaseOffset + columnIndex;
            const std::uint32_t mortonIndex = mortonRowBits | mortonColumnBits;
            if constexpr (ToMorton) {
                destination[mortonIndex] = source[linearIndex];
            } else {
                destination[linearIndex] = source[mortonIndex];
            }
            mortonColumnBits = incrementDilatedAxis2D(mortonColumnBits, morton2DCoordinateXMask);
        }
    }
}

} // namespace detail

template <typename ElementType>
inline void swizzleRowMajorToMorton2D(std::span<const ElementType> rowMajorSource,
                                      std::span<ElementType> mortonDestination, std::uint32_t sideDimension) noexcept {
    detail::copyRowMajorAndMorton2D<true>(rowMajorSource, mortonDestination, sideDimension);
}

template <typename ElementType, std::uint32_t sideDimension>
inline void swizzleRowMajorBytesToMorton2D(
    const std::byte* rowMajorSourceBytes,
    std::span<ElementType, sideDimension * sideDimension> mortonDestination) noexcept {
    static_assert(std::has_single_bit(sideDimension));
    std::array<ElementType, sideDimension> rowScratch{};
    constexpr std::size_t rowByteCount = static_cast<std::size_t>(sideDimension) * sizeof(ElementType);
    for (std::uint32_t rowIndex = 0U; rowIndex < sideDimension; ++rowIndex) {
        std::memcpy(rowScratch.data(), rowMajorSourceBytes + static_cast<std::size_t>(rowIndex) * rowByteCount,
                    rowByteCount);
        const std::uint32_t mortonRowBits = encodeMorton2DShiftedY(rowIndex);
        std::uint32_t mortonColumnBits = 0U;
        for (std::uint32_t columnIndex = 0U; columnIndex < sideDimension; ++columnIndex) {
            mortonDestination[mortonRowBits | mortonColumnBits] = rowScratch[columnIndex];
            mortonColumnBits = incrementDilatedAxis2D(mortonColumnBits, morton2DCoordinateXMask);
        }
    }
}

template <typename ElementType, std::uint32_t sideDimension>
inline void swizzleRowMajorBytesToMortonTiled2D(
    const std::byte* rowMajorSourceBytes,
    std::span<ElementType, sideDimension * sideDimension> mortonTiledDestination) noexcept {
    static_assert(std::has_single_bit(sideDimension) && sideDimension >= tiledGrid2DTileDimension);
    constexpr std::uint32_t tilesPerSide = sideDimension >> tiledGrid2DTileDimensionShift;
    std::array<ElementType, sideDimension> rowScratch{};
    constexpr std::size_t rowByteCount = static_cast<std::size_t>(sideDimension) * sizeof(ElementType);
    for (std::uint32_t rowIndex = 0U; rowIndex < sideDimension; ++rowIndex) {
        std::memcpy(rowScratch.data(), rowMajorSourceBytes + static_cast<std::size_t>(rowIndex) * rowByteCount,
                    rowByteCount);
        const std::uint32_t mortonTileRowBits = encodeMorton2DShiftedY(rowIndex >> tiledGrid2DTileDimensionShift);
        const std::uint32_t intraTileRowOffset = (rowIndex & tiledGrid2DTileCoordinateMask)
                                                 << tiledGrid2DTileDimensionShift;
        for (std::uint32_t tileColumn = 0U; tileColumn < tilesPerSide; ++tileColumn) {
            const std::uint32_t destinationBase =
                ((mortonTileRowBits | dilateBits2D(tileColumn)) << tiledGrid2DCellsPerTileShift) | intraTileRowOffset;
            const std::uint32_t sourceColumnBase = tileColumn << tiledGrid2DTileDimensionShift;
            std::memcpy(mortonTiledDestination.data() + destinationBase, rowScratch.data() + sourceColumnBase,
                        tiledGrid2DTileDimension * sizeof(ElementType));
        }
    }
}

template <typename ElementType>
inline void unswizzleMorton2DToRowMajor(std::span<const ElementType> mortonSource,
                                        std::span<ElementType> rowMajorDestination,
                                        std::uint32_t sideDimension) noexcept {
    detail::copyRowMajorAndMorton2D<false>(mortonSource, rowMajorDestination, sideDimension);
}

template <typename ElementType>
inline void initializeTiledGrid2D(TiledGrid2D<ElementType>& grid, std::uint32_t dimensionX, std::uint32_t dimensionY,
                                  const ElementType& fillValue = ElementType{}) {
    grid.dimensionX = dimensionX;
    grid.dimensionY = dimensionY;
    grid.tileStrideX = computeTiledGrid2DTileCount(dimensionX);
    grid.tileCountY = computeTiledGrid2DTileCount(dimensionY);
    grid.cells.assign(static_cast<std::size_t>(grid.tileStrideX) * static_cast<std::size_t>(grid.tileCountY) *
                          tiledGrid2DCellsPerTile,
                      fillValue);
}

template <typename ElementType>
[[nodiscard]] inline const ElementType& readTiledGrid2D(const TiledGrid2D<ElementType>& grid, std::uint32_t coordinateX,
                                                        std::uint32_t coordinateY) noexcept {
    return grid.cells[encodeTiledIndex2D(coordinateX, coordinateY, grid.tileStrideX)];
}

template <typename ElementType>
inline void writeTiledGrid2D(TiledGrid2D<ElementType>& grid, std::uint32_t coordinateX, std::uint32_t coordinateY,
                             const ElementType& value) noexcept {
    grid.cells[encodeTiledIndex2D(coordinateX, coordinateY, grid.tileStrideX)] = value;
}

template <typename ElementType>
inline void initializeMortonGrid3D(MortonGrid3D<ElementType>& grid, std::uint32_t dimensionX, std::uint32_t dimensionY,
                                   std::uint32_t dimensionZ, const ElementType& fillValue = ElementType{}) {
    grid.layout = makeCompactMorton3DLayoutDescriptor(dimensionX, dimensionY, dimensionZ);
    if (!grid.layout.valid) {
        grid.cells.clear();
        return;
    }
    grid.cells.assign(grid.layout.totalCellCount, fillValue);
}

template <typename ElementType>
[[nodiscard]] inline const ElementType& readMortonGrid3D(const MortonGrid3D<ElementType>& grid,
                                                         std::uint32_t coordinateX, std::uint32_t coordinateY,
                                                         std::uint32_t coordinateZ) noexcept {
    return grid.cells[encodeCompactMorton3D(grid.layout, coordinateX, coordinateY, coordinateZ)];
}

template <typename ElementType>
inline void writeMortonGrid3D(MortonGrid3D<ElementType>& grid, std::uint32_t coordinateX, std::uint32_t coordinateY,
                              std::uint32_t coordinateZ, const ElementType& value) noexcept {
    grid.cells[encodeCompactMorton3D(grid.layout, coordinateX, coordinateY, coordinateZ)] = value;
}

} // namespace derivean::terrain::spatialLayout
