#pragma once
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "terrain-surface/schema/SurfaceGeometry.hpp"
#include <cstdint>
#include <optional>
#include <span>

namespace derivean::engine::terrainDetail {
inline constexpr std::uint16_t surfacePointListBit = 0x8000;
static_assert(maximumSourcePoints < surfacePointListBit);

[[nodiscard]] constexpr std::uint16_t surfaceVolumePointPlusOne(std::optional<std::uint32_t> point) {
    return point && *point < maximumSourcePoints ? static_cast<std::uint16_t>(*point + 1) : 0;
}

// Single owners and unknown provenance have no exception list.
[[nodiscard]] inline std::span<const std::uint16_t> surfaceVolumePoints(const SurfaceGeometry& geometry,
                                                                        const SurfaceCell& cell) {
    if (cell.volumePointPlusOne < surfacePointListBit) {
        return {};
    }
    const auto index = static_cast<std::size_t>(cell.volumePointPlusOne - surfacePointListBit);
    if (index >= geometry.connectedOffsets.size()) {
        return {};
    }
    const auto offset = geometry.connectedOffsets[index];
    const std::span<const std::uint16_t> points = geometry.connectedPoints;
    if (offset >= points.size() || points[offset] > points.size() - offset - 1) {
        return {};
    }
    return points.subspan(offset + 1, points[offset]);
}
} // namespace derivean::engine::terrainDetail
