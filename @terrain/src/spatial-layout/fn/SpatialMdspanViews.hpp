// Zero-overhead C++23 std::mdspan view builders for MortonGrid2D, MortonGrid3D, TiledGrid2D, and raw contiguous
// buffers using MortonZOrderLayout2D/3D and HybridTiledLayout2D/3D / MortonTiledLayout2D.
#pragma once

#include "spatial-layout/schema/HybridTiledMdspanLayouts.hpp"
#include "spatial-layout/schema/MortonGrid2D.hpp"
#include "spatial-layout/schema/MortonGrid3D.hpp"
#include "spatial-layout/schema/MortonMdspanLayouts.hpp"
#include "spatial-layout/schema/TiledGrid2D.hpp"

#include <cstddef>
#include <cstdint>
#include <mdspan>
#include <span>

namespace derivean::terrain::spatialLayout {

using DynamicExtents2D = std::dextents<std::size_t, 2U>;
using DynamicExtents3D = std::dextents<std::size_t, 3U>;

template <typename ElementType> using MortonMdspan2D = std::mdspan<ElementType, DynamicExtents2D, MortonZOrderLayout2D>;

template <typename ElementType> using MortonMdspan3D = std::mdspan<ElementType, DynamicExtents3D, MortonZOrderLayout3D>;

template <typename ElementType, std::uint32_t TileSideLength = tiledGrid2DTileDimension>
using HybridTiledMdspan2D = std::mdspan<ElementType, DynamicExtents2D, HybridTiledLayout2D<TileSideLength>>;

template <typename ElementType, std::uint32_t TileSideLength = tiledGrid2DTileDimension>
using MortonTiledMdspan2D = std::mdspan<ElementType, DynamicExtents2D, MortonTiledLayout2D<TileSideLength>>;

template <typename ElementType, std::uint32_t BrickSideLength = mortonBrick4Dimension>
using HybridTiledMdspan3D = std::mdspan<ElementType, DynamicExtents3D, HybridTiledLayout3D<BrickSideLength>>;

template <typename ElementType>
[[nodiscard]] constexpr MortonMdspan2D<ElementType> makeMortonMdspan(std::span<ElementType> storage,
                                                                     std::uint32_t rowCount,
                                                                     std::uint32_t columnCount) noexcept {
    return MortonMdspan2D<ElementType>(storage.data(), DynamicExtents2D{rowCount, columnCount});
}

template <typename ElementType>
[[nodiscard]] inline MortonMdspan2D<ElementType> makeMortonMdspan(MortonGrid2D<ElementType>& grid) noexcept {
    return MortonMdspan2D<ElementType>(grid.cells.data(), DynamicExtents2D{grid.sideDimension, grid.sideDimension});
}

template <typename ElementType>
[[nodiscard]] inline MortonMdspan2D<const ElementType> makeMortonMdspan(
    const MortonGrid2D<ElementType>& grid) noexcept {
    return MortonMdspan2D<const ElementType>(grid.cells.data(),
                                             DynamicExtents2D{grid.sideDimension, grid.sideDimension});
}

template <typename ElementType>
[[nodiscard]] constexpr MortonMdspan3D<ElementType> makeMortonMdspan(std::span<ElementType> storage,
                                                                     std::uint32_t depthCount, std::uint32_t rowCount,
                                                                     std::uint32_t columnCount) noexcept {
    return MortonMdspan3D<ElementType>(storage.data(), DynamicExtents3D{depthCount, rowCount, columnCount});
}

template <typename ElementType>
[[nodiscard]] inline MortonMdspan3D<ElementType> makeMortonMdspan(MortonGrid3D<ElementType>& grid) noexcept {
    return MortonMdspan3D<ElementType>(
        grid.cells.data(), DynamicExtents3D{grid.layout.dimensionZ, grid.layout.dimensionY, grid.layout.dimensionX});
}

template <typename ElementType>
[[nodiscard]] inline MortonMdspan3D<const ElementType> makeMortonMdspan(
    const MortonGrid3D<ElementType>& grid) noexcept {
    return MortonMdspan3D<const ElementType>(
        grid.cells.data(), DynamicExtents3D{grid.layout.dimensionZ, grid.layout.dimensionY, grid.layout.dimensionX});
}

template <std::uint32_t TileSideLength = tiledGrid2DTileDimension, typename ElementType>
[[nodiscard]] constexpr HybridTiledMdspan2D<ElementType, TileSideLength> makeHybridTiledMdspan(
    std::span<ElementType> storage, std::uint32_t rowCount, std::uint32_t columnCount) noexcept {
    return HybridTiledMdspan2D<ElementType, TileSideLength>(storage.data(), DynamicExtents2D{rowCount, columnCount});
}

template <typename ElementType>
[[nodiscard]] inline HybridTiledMdspan2D<ElementType, tiledGrid2DTileDimension> makeHybridTiledMdspan(
    TiledGrid2D<ElementType>& grid) noexcept {
    return HybridTiledMdspan2D<ElementType, tiledGrid2DTileDimension>(
        grid.cells.data(), DynamicExtents2D{grid.dimensionY, grid.dimensionX});
}

template <typename ElementType>
[[nodiscard]] inline HybridTiledMdspan2D<const ElementType, tiledGrid2DTileDimension> makeHybridTiledMdspan(
    const TiledGrid2D<ElementType>& grid) noexcept {
    return HybridTiledMdspan2D<const ElementType, tiledGrid2DTileDimension>(
        grid.cells.data(), DynamicExtents2D{grid.dimensionY, grid.dimensionX});
}

template <std::uint32_t TileSideLength = tiledGrid2DTileDimension, typename ElementType>
[[nodiscard]] constexpr MortonTiledMdspan2D<ElementType, TileSideLength> makeMortonTiledMdspan(
    std::span<ElementType> storage, std::uint32_t rowCount, std::uint32_t columnCount) noexcept {
    return MortonTiledMdspan2D<ElementType, TileSideLength>(storage.data(), DynamicExtents2D{rowCount, columnCount});
}

template <std::uint32_t BrickSideLength = mortonBrick4Dimension, typename ElementType>
[[nodiscard]] constexpr HybridTiledMdspan3D<ElementType, BrickSideLength> makeHybridTiledMdspan3D(
    std::span<ElementType> storage, std::uint32_t depthCount, std::uint32_t rowCount,
    std::uint32_t columnCount) noexcept {
    return HybridTiledMdspan3D<ElementType, BrickSideLength>(storage.data(),
                                                             DynamicExtents3D{depthCount, rowCount, columnCount});
}

} // namespace derivean::terrain::spatialLayout
