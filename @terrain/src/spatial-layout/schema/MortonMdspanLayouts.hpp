// Shared C++23 std::mdspan layout-mapping base plus 2D/3D Morton (Z-order) layout policies enabling zero-overhead
// multi-dimensional subscripting grid[row, column] and grid[depth, row, column] (Morton 1966; Raman & Wise 2008).
#pragma once

#include "spatial-layout/fn/CompactMorton3D.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"

#include <algorithm>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <mdspan>

namespace derivean::terrain::spatialLayout {

// Shared C++23 LayoutMapping boilerplate for injective, non-strided spatial curve and tiled mappings.
template <class Extents, class LayoutPolicy> struct SpatialMdspanMappingBase {
    using extents_type = Extents;
    using index_type = typename Extents::index_type;
    using size_type = typename Extents::size_type;
    using rank_type = typename Extents::rank_type;
    using layout_type = LayoutPolicy;

    constexpr SpatialMdspanMappingBase() noexcept = default;

    constexpr explicit SpatialMdspanMappingBase(const extents_type& extentsValue) noexcept : extents_(extentsValue) {
    }

    [[nodiscard]] constexpr const extents_type& extents() const noexcept {
        return extents_;
    }

    [[nodiscard]] static constexpr bool is_always_unique() noexcept {
        return true;
    }

    [[nodiscard]] static constexpr bool is_always_exhaustive() noexcept {
        return false;
    }

    [[nodiscard]] static constexpr bool is_always_strided() noexcept {
        return false;
    }

    [[nodiscard]] constexpr bool is_unique() const noexcept {
        return true;
    }

    [[nodiscard]] constexpr bool is_strided() const noexcept {
        return false;
    }

  protected:
    extents_type extents_{};
};

// Standard C++23 std::mdspan layout policy mapping (rowIndex, columnIndex) -> encodeMorton2D(columnIndex, rowIndex).
struct MortonZOrderLayout2D {
    template <class Extents> struct mapping : SpatialMdspanMappingBase<Extents, MortonZOrderLayout2D> {
        static_assert(Extents::rank() == 2U, "MortonZOrderLayout2D requires rank-2 extents.");

        using Base = SpatialMdspanMappingBase<Extents, MortonZOrderLayout2D>;
        using typename Base::extents_type;
        using typename Base::index_type;

        constexpr mapping() noexcept = default;

        constexpr explicit mapping(const extents_type& extentsValue) noexcept : Base(extentsValue) {
            const auto rowCount = static_cast<std::uint32_t>(this->extents_.extent(0U));
            const auto columnCount = static_cast<std::uint32_t>(this->extents_.extent(1U));
            const std::uint32_t maximumSide =
                (rowCount > 0U && columnCount > 0U) ? std::max(rowCount, columnCount) : 0U;
            paddedSideDimension_ = maximumSide > 0U ? std::bit_ceil(maximumSide) : 0U;
        }

        [[nodiscard]] constexpr index_type required_span_size() const noexcept {
            return static_cast<index_type>(static_cast<std::size_t>(paddedSideDimension_) *
                                           static_cast<std::size_t>(paddedSideDimension_));
        }

        template <class RowIndexType, class ColumnIndexType>
            requires(std::is_convertible_v<RowIndexType, index_type> &&
                     std::is_convertible_v<ColumnIndexType, index_type>)
        [[nodiscard]] constexpr index_type operator()(RowIndexType rowIndex,
                                                      ColumnIndexType columnIndex) const noexcept {
            return static_cast<index_type>(
                encodeMorton2D(static_cast<std::uint32_t>(columnIndex), static_cast<std::uint32_t>(rowIndex)));
        }

        [[nodiscard]] constexpr bool is_exhaustive() const noexcept {
            const auto rowCount = static_cast<std::uint32_t>(this->extents_.extent(0U));
            const auto columnCount = static_cast<std::uint32_t>(this->extents_.extent(1U));
            return rowCount == columnCount && rowCount == paddedSideDimension_;
        }

        template <class OtherExtents>
        [[nodiscard]] friend constexpr bool operator==(const mapping& left,
                                                       const mapping<OtherExtents>& right) noexcept {
            return left.extents() == right.extents();
        }

      private:
        std::uint32_t paddedSideDimension_ = 0U;
    };
};

// Standard C++23 std::mdspan layout policy mapping (depthIndex, rowIndex, columnIndex) -> compact dense 3D Morton
// index matching MortonGrid3D (coordinateX = columnIndex, coordinateY = rowIndex, coordinateZ = depthIndex).
struct MortonZOrderLayout3D {
    template <class Extents> struct mapping : SpatialMdspanMappingBase<Extents, MortonZOrderLayout3D> {
        static_assert(Extents::rank() == 3U, "MortonZOrderLayout3D requires rank-3 extents.");

        using Base = SpatialMdspanMappingBase<Extents, MortonZOrderLayout3D>;
        using typename Base::extents_type;
        using typename Base::index_type;

        constexpr mapping() noexcept = default;

        constexpr explicit mapping(const extents_type& extentsValue) noexcept : Base(extentsValue) {
            const auto depthCount = static_cast<std::uint32_t>(this->extents_.extent(0U));
            const auto rowCount = static_cast<std::uint32_t>(this->extents_.extent(1U));
            const auto columnCount = static_cast<std::uint32_t>(this->extents_.extent(2U));
            if (depthCount > 0U && rowCount > 0U && columnCount > 0U) {
                descriptor_ = makeCompactMorton3DLayoutDescriptor(std::bit_ceil(columnCount), std::bit_ceil(rowCount),
                                                                  std::bit_ceil(depthCount));
            }
        }

        [[nodiscard]] constexpr const CompactMorton3DLayoutDescriptor& descriptor() const noexcept {
            return descriptor_;
        }

        [[nodiscard]] constexpr index_type required_span_size() const noexcept {
            return static_cast<index_type>(descriptor_.totalCellCount);
        }

        template <class DepthIndexType, class RowIndexType, class ColumnIndexType>
            requires(std::is_convertible_v<DepthIndexType, index_type> &&
                     std::is_convertible_v<RowIndexType, index_type> &&
                     std::is_convertible_v<ColumnIndexType, index_type>)
        [[nodiscard]] constexpr index_type operator()(DepthIndexType depthIndex, RowIndexType rowIndex,
                                                      ColumnIndexType columnIndex) const noexcept {
            return static_cast<index_type>(encodeCompactMorton3D(descriptor_, static_cast<std::uint32_t>(columnIndex),
                                                                 static_cast<std::uint32_t>(rowIndex),
                                                                 static_cast<std::uint32_t>(depthIndex)));
        }

        [[nodiscard]] static constexpr bool is_always_unique() noexcept {
            return false;
        }

        [[nodiscard]] constexpr bool is_unique() const noexcept {
            return descriptor_.valid;
        }

        [[nodiscard]] constexpr bool is_exhaustive() const noexcept {
            return descriptor_.valid &&
                   static_cast<std::uint32_t>(this->extents_.extent(0U)) == descriptor_.dimensionZ &&
                   static_cast<std::uint32_t>(this->extents_.extent(1U)) == descriptor_.dimensionY &&
                   static_cast<std::uint32_t>(this->extents_.extent(2U)) == descriptor_.dimensionX;
        }

        template <class OtherExtents>
        [[nodiscard]] friend constexpr bool operator==(const mapping& left,
                                                       const mapping<OtherExtents>& right) noexcept {
            return left.extents() == right.extents();
        }

      private:
        CompactMorton3DLayoutDescriptor descriptor_{};
    };
};

} // namespace derivean::terrain::spatialLayout
