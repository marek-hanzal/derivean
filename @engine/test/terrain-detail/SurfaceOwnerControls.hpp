#pragma once
#include "TerrainControls.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"

namespace derivean::engine::test::terrainChecks {
// Four tiles of 8³ disconnected iron tetrahedra fill all compact owner slots.
// One more body in a fifth tile changes the stride of the same 64³ page.
inline constexpr std::array ownerTileOrigins{voxelGrid::VoxelIndex{}, voxelGrid::VoxelIndex{32, 0, 0},
                                             voxelGrid::VoxelIndex{0, 32, 0}, voxelGrid::VoxelIndex{32, 32, 0},
                                             voxelGrid::VoxelIndex{0, 0, 32}};

[[nodiscard]] inline Coverage buildOwnerPage() {
    ControlPoints points;
    for (const auto lower : ownerTileOrigins) {
        const auto count = lower == ownerTileOrigins.back() ? 1 : 512;
        for (int position = 0; position < count; ++position) {
            const auto column = position % 8;
            const auto row = (position / 8) % 8;
            const auto layer = position / 64;
            // Alternating corners of a 1.5-voxel cube centred at a voxel centre.
            // Every coordinate is dyadic so translation preserves the S04 inputs.
            const auto corner = [&](int horizontal, int vertical, int depth) {
                constexpr double edge = voxelGrid::VoxelEdgeMeters;
                return Vector3Double{(lower.coordinateX + 3 * column + 2.5 + 0.75 * horizontal) * edge,
                                     (lower.coordinateY + 3 * row + 2.5 + 0.75 * vertical) * edge,
                                     (lower.coordinateZ + 3 * layer + 2.5 + 0.75 * depth) * edge};
            };
            const world::MaterialVolume support{
                {corner(1, 1, 1), corner(1, -1, -1), corner(-1, 1, -1), corner(-1, -1, 1)}};
            points.push_back(voxelControl::uniformMatter(support, 0));
        }
    }
    return checked(terrainDetail::buildCoverage(makeSource(std::move(points), 1)));
}
} // namespace derivean::engine::test::terrainChecks
