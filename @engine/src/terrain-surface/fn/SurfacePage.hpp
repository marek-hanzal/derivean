#pragma once
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::engine::terrainDetail {
inline constexpr auto surfacePageEdgeVoxels = 2 * surfaceEdgeVoxels;
inline constexpr std::uint32_t maximumSurfacePageTextures = 2048;
static_assert(surfacePageEdgeVoxels == 64);

[[nodiscard]] constexpr voxelGrid::VoxelIndex surfacePageOrigin(voxelGrid::VoxelIndex index) {
    // Floor to a multiple of 64, including negative coordinates and both int64 endpoints.
    const auto anchor = [](std::int64_t coordinate) {
        const auto remainder = coordinate % surfacePageEdgeVoxels;
        return coordinate - (remainder < 0 ? remainder + surfacePageEdgeVoxels : remainder);
    };
    return {anchor(index.coordinateX), anchor(index.coordinateY), anchor(index.coordinateZ)};
}

// Sharing the optical source is insufficient. A borrowed exposure or a mixed
// occupied volume can have the same appearance but a different geometric owner.
[[nodiscard]] inline bool canShareSurfaceSlot(const SurfaceGeometry& geometry) {
    if (geometry.exposures.size() != 1 || geometry.cells.empty()) {
        return false;
    }
    const auto owner = geometry.cells.front().volumePointPlusOne;
    return std::ranges::all_of(geometry.cells, [owner](const SurfaceCell& cell) {
        return cell.volumePointPlusOne == owner;
    });
}

[[nodiscard]] inline std::size_t surfaceTextureBound(const SurfaceGeometry& geometry) {
    return canShareSurfaceSlot(geometry) ? 1 : geometry.cells.size();
}

// Sum the tile bounds first. A new neighbour can change the stride of every face on the page.
[[nodiscard]] constexpr std::size_t surfaceFaceStrideBytes(std::size_t pageTextureBound) {
    return pageTextureBound <= maximumSurfacePageTextures ? sizeof(std::uint32_t) : 16;
}

// A 512-wide RGBA32F row holds 2048 channels. Each slot needs eight optical
// channels and one independent source point. Round only after summing the page.
[[nodiscard]] constexpr std::size_t surfaceAtlasBytes(std::size_t pageTextureBound) {
    constexpr std::size_t channelsPerRow = 2048;
    const auto rows = (pageTextureBound * 9 + channelsPerRow - 1) / channelsPerRow;
    return rows * channelsPerRow * sizeof(float);
}

// Low to high bits: three unsigned 6-bit cell offsets, the S09b face ordinal
// (-X, +X, -Y, +Y, -Z, +Z), then the complete 11-bit page-local texture slot.
// Pages requiring more slots must split or use the full-size representation.
[[nodiscard]] constexpr std::optional<std::uint32_t> packSurfaceFace(voxelGrid::VoxelIndex origin,
                                                                     voxelGrid::VoxelIndex index,
                                                                     std::uint32_t faceOrdinal,
                                                                     std::uint32_t textureSlot) {
    if (faceOrdinal >= 6 || textureSlot >= maximumSurfacePageTextures || surfacePageOrigin(index) != origin) {
        return std::nullopt;
    }
    const auto column = static_cast<std::uint32_t>(index.coordinateX - origin.coordinateX);
    const auto row = static_cast<std::uint32_t>(index.coordinateY - origin.coordinateY);
    const auto layer = static_cast<std::uint32_t>(index.coordinateZ - origin.coordinateZ);
    return column | (row << 6U) | (layer << 12U) | (faceOrdinal << 18U) | (textureSlot << 21U);
}
} // namespace derivean::engine::terrainDetail
