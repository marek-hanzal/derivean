#pragma once
#include "matter-query/schema/VolumeContribution.hpp"
#include <cmath>
#include <optional>
#include <span>

namespace derivean::engine::voxelGrid {
// A texture may come from an adjacent discarded cell. Only actual volume in the
// occupied voxel can identify a unique source for an ambiguous projected boundary.
[[nodiscard]] inline std::optional<std::uint32_t> uniqueVolumePoint(
    std::span<const world::VolumeContribution> contributions) {
    std::optional<std::uint32_t> owner;
    for (const auto& contribution : contributions) {
        const double volume = contribution.occupiedCubicMeters;
        if (!std::isfinite(volume) || volume < 0) {
            return std::nullopt;
        }
        if (volume > 0) {
            if (owner && *owner != contribution.point) {
                return std::nullopt;
            }
            owner = contribution.point;
        }
    }
    return owner;
}
} // namespace derivean::engine::voxelGrid
