// C++23 std::mdspan custom layout policies for hybrid 2D (8x8 linear & Morton-tiled) and 3D (4x4x4 / 8x8x8 vertical-
// first Morton-brick) tiled layouts enabling zero-overhead grid[row, column] and grid[depth, row, column] indexing.
#pragma once

#include "spatial-layout/constant/SpatialLayoutConstants.hpp"
#include "spatial-layout/fn/CompactMorton3D.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/schema/MortonMdspanLayouts.hpp"

#include <algorithm>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <mdspan>

namespace derivean::terrain::spatialLayout {

// Tiled 2D layout of TileSideLength x TileSideLength linear intra-tile rows. When MortonOrderedMacroTiles is false,
// macro-tiles are row-major (matching TiledGrid2D bit-for-bit at TileSideLength == 8U for arbitrary dimensions); when
// true, macro-tiles follow a 2D Morton Z-order curve (matching encodeMortonTiledIndex2D bit-for-bit).
template <std::uint32_t TileSideLength = tiledGrid2DTileDimension, bool MortonOrderedMacroTiles = false>
struct HybridTiledLayout2D {
    static_assert(std::has_single_bit(TileSideLength) && TileSideLength >= 2U,
                  "HybridTiledLayout2D requires a power-of-two tile side length >= 2.");

    static constexpr std::uint32_t tileSideShift = static_cast<std::uint32_t>(std::countr_zero(TileSideLength));
    static constexpr std::uint32_t tileCoordinateMask = TileSideLength - 1U;
    static constexpr std::uint32_t cellsPerTileShift = 2U * tileSideShift;
    static constexpr std::uint32_t cellsPerTile = 1U << cellsPerTileShift;

    template <class Extents>
    struct mapping : SpatialMdspanMappingBase<Extents, HybridTiledLayout2D<TileSideLength, MortonOrderedMacroTiles>> {
        static_assert(Extents::rank() == 2U, "HybridTiledLayout2D requires rank-2 extents.");

        using Base = SpatialMdspanMappingBase<Extents, HybridTiledLayout2D<TileSideLength, MortonOrderedMacroTiles>>;
        using typename Base::extents_type;
        using typename Base::index_type;

        constexpr mapping() noexcept = default;

        constexpr explicit mapping(const extents_type& extentsValue) noexcept : Base(extentsValue) {
            const auto tileCountY =
                (static_cast<std::uint32_t>(this->extents_.extent(0U)) + tileCoordinateMask) >> tileSideShift;
            const auto tileCountX =
                (static_cast<std::uint32_t>(this->extents_.extent(1U)) + tileCoordinateMask) >> tileSideShift;
            if constexpr (MortonOrderedMacroTiles) {
                const std::uint32_t maximumTiles =
                    (tileCountY > 0U && tileCountX > 0U) ? std::max(tileCountY, tileCountX) : 0U;
                tileStrideX_ = maximumTiles > 0U ? std::bit_ceil(maximumTiles) : 0U;
                tileCountY_ = tileStrideX_;
            } else {
                tileStrideX_ = (tileCountY > 0U && tileCountX > 0U) ? tileCountX : 0U;
                tileCountY_ = (tileCountY > 0U && tileCountX > 0U) ? tileCountY : 0U;
            }
        }

        [[nodiscard]] constexpr index_type required_span_size() const noexcept {
            return static_cast<index_type>(static_cast<std::size_t>(tileCountY_) *
                                           static_cast<std::size_t>(tileStrideX_) *
                                           static_cast<std::size_t>(cellsPerTile));
        }

        template <class RowIndexType, class ColumnIndexType>
            requires(std::is_convertible_v<RowIndexType, index_type> &&
                     std::is_convertible_v<ColumnIndexType, index_type>)
        [[nodiscard]] constexpr index_type operator()(RowIndexType rowIndex,
                                                      ColumnIndexType columnIndex) const noexcept {
            const auto coordinateY = static_cast<std::uint32_t>(rowIndex);
            const auto coordinateX = static_cast<std::uint32_t>(columnIndex);
            const std::uint32_t macroTileIndex = [&]() noexcept -> std::uint32_t {
                if constexpr (MortonOrderedMacroTiles) {
                    return encodeMorton2D(coordinateX >> tileSideShift, coordinateY >> tileSideShift);
                } else {
                    return (coordinateY >> tileSideShift) * tileStrideX_ + (coordinateX >> tileSideShift);
                }
            }();
            const std::uint32_t intraTileOffset =
                ((coordinateY & tileCoordinateMask) << tileSideShift) | (coordinateX & tileCoordinateMask);
            return static_cast<index_type>((static_cast<std::size_t>(macroTileIndex) << cellsPerTileShift) |
                                           static_cast<std::size_t>(intraTileOffset));
        }

        [[nodiscard]] constexpr bool is_exhaustive() const noexcept {
            if constexpr (MortonOrderedMacroTiles) {
                const std::uint32_t paddedSide = tileStrideX_ << tileSideShift;
                return static_cast<std::uint32_t>(this->extents_.extent(0U)) == paddedSide &&
                       static_cast<std::uint32_t>(this->extents_.extent(1U)) == paddedSide;
            } else {
                return (static_cast<std::uint32_t>(this->extents_.extent(0U)) & tileCoordinateMask) == 0U &&
                       (static_cast<std::uint32_t>(this->extents_.extent(1U)) & tileCoordinateMask) == 0U;
            }
        }

        template <class OtherExtents>
        [[nodiscard]] friend constexpr bool operator==(const mapping& left,
                                                       const mapping<OtherExtents>& right) noexcept {
            return left.extents() == right.extents();
        }

      private:
        std::uint32_t tileStrideX_ = 0U;
        std::uint32_t tileCountY_ = 0U;
    };
};

template <std::uint32_t TileSideLength = tiledGrid2DTileDimension>
using MortonTiledLayout2D = HybridTiledLayout2D<TileSideLength, true>;

// Compact 3D Morton macro-bricks of BrickSideLength^3 cells with vertical-first (Y-innermost) stride-1 intra-brick
// layout. Matches encodeMortonTiled4x4x4VerticalFirst3D bit-for-bit when BrickSideLength == 4U, and supports 8x8x8
// bricks when BrickSideLength == 8U.
template <std::uint32_t BrickSideLength = mortonBrick4Dimension> struct HybridTiledLayout3D {
    static_assert(std::has_single_bit(BrickSideLength) && BrickSideLength >= 2U,
                  "HybridTiledLayout3D requires a power-of-two brick side length >= 2.");

    static constexpr std::uint32_t brickSideShift = static_cast<std::uint32_t>(std::countr_zero(BrickSideLength));
    static constexpr std::uint32_t brickCoordinateMask = BrickSideLength - 1U;
    static constexpr std::uint32_t cellsPerBrickShift = 3U * brickSideShift;
    static constexpr std::uint32_t cellsPerBrick = 1U << cellsPerBrickShift;

    template <class Extents> struct mapping : SpatialMdspanMappingBase<Extents, HybridTiledLayout3D<BrickSideLength>> {
        static_assert(Extents::rank() == 3U, "HybridTiledLayout3D requires rank-3 extents.");

        using Base = SpatialMdspanMappingBase<Extents, HybridTiledLayout3D<BrickSideLength>>;
        using typename Base::extents_type;
        using typename Base::index_type;

        constexpr mapping() noexcept = default;

        constexpr explicit mapping(const extents_type& extentsValue) noexcept : Base(extentsValue) {
            const auto bricksZ =
                (static_cast<std::uint32_t>(this->extents_.extent(0U)) + brickCoordinateMask) >> brickSideShift;
            const auto bricksY =
                (static_cast<std::uint32_t>(this->extents_.extent(1U)) + brickCoordinateMask) >> brickSideShift;
            const auto bricksX =
                (static_cast<std::uint32_t>(this->extents_.extent(2U)) + brickCoordinateMask) >> brickSideShift;
            if (bricksZ > 0U && bricksY > 0U && bricksX > 0U) {
                microBrickLayout_ = makeCompactMorton3DLayoutDescriptor(std::bit_ceil(bricksX), std::bit_ceil(bricksY),
                                                                        std::bit_ceil(bricksZ));
            }
        }

        [[nodiscard]] constexpr const CompactMorton3DLayoutDescriptor& microBrickLayout() const noexcept {
            return microBrickLayout_;
        }

        [[nodiscard]] constexpr index_type required_span_size() const noexcept {
            return static_cast<index_type>(static_cast<std::size_t>(microBrickLayout_.totalCellCount) *
                                           static_cast<std::size_t>(cellsPerBrick));
        }

        template <class DepthIndexType, class RowIndexType, class ColumnIndexType>
            requires(std::is_convertible_v<DepthIndexType, index_type> &&
                     std::is_convertible_v<RowIndexType, index_type> &&
                     std::is_convertible_v<ColumnIndexType, index_type>)
        [[nodiscard]] constexpr index_type operator()(DepthIndexType depthIndex, RowIndexType rowIndex,
                                                      ColumnIndexType columnIndex) const noexcept {
            const auto coordinateZ = static_cast<std::uint32_t>(depthIndex);
            const auto coordinateY = static_cast<std::uint32_t>(rowIndex);
            const auto coordinateX = static_cast<std::uint32_t>(columnIndex);
            const std::uint32_t brickCode =
                encodeCompactMorton3D(microBrickLayout_, coordinateX >> brickSideShift, coordinateY >> brickSideShift,
                                      coordinateZ >> brickSideShift);
            const std::uint32_t intraBrickOffset = ((coordinateZ & brickCoordinateMask) << (2U * brickSideShift)) |
                                                   ((coordinateX & brickCoordinateMask) << brickSideShift) |
                                                   (coordinateY & brickCoordinateMask);
            return static_cast<index_type>((static_cast<std::size_t>(brickCode) << cellsPerBrickShift) |
                                           static_cast<std::size_t>(intraBrickOffset));
        }

        [[nodiscard]] static constexpr bool is_always_unique() noexcept {
            return false;
        }

        [[nodiscard]] constexpr bool is_unique() const noexcept {
            return microBrickLayout_.valid;
        }

        [[nodiscard]] constexpr bool is_exhaustive() const noexcept {
            return microBrickLayout_.valid &&
                   static_cast<std::uint32_t>(this->extents_.extent(0U)) ==
                       (microBrickLayout_.dimensionZ << brickSideShift) &&
                   static_cast<std::uint32_t>(this->extents_.extent(1U)) ==
                       (microBrickLayout_.dimensionY << brickSideShift) &&
                   static_cast<std::uint32_t>(this->extents_.extent(2U)) ==
                       (microBrickLayout_.dimensionX << brickSideShift);
        }

        template <class OtherExtents>
        [[nodiscard]] friend constexpr bool operator==(const mapping& left,
                                                       const mapping<OtherExtents>& right) noexcept {
            return left.extents() == right.extents();
        }

      private:
        CompactMorton3DLayoutDescriptor microBrickLayout_{};
    };
};

} // namespace derivean::terrain::spatialLayout
