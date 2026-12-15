#pragma once
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include <algorithm>

namespace derivean::engine::test {
inline terrainDetail::Coverage surfaceTransferCoverage(double position, std::uint64_t revision, double height = 2.,
                                                       double temperatureKelvin = 1800, bool remoteFirst = false) {
    voxelControl::ControlPoints points;
    terrainChecks::addBox(points, {-8, -8, -8}, {40, 8, height});
    const auto offset = points.size();
    terrainChecks::addBox(points, {position, 1, 2.5}, {position + 1, 2, 3.5});
    if (remoteFirst) {
        std::ranges::rotate(points, points.begin() + static_cast<std::ptrdiff_t>(offset));
    }
    return terrainChecks::checked(
        terrainDetail::buildCoverage(terrainChecks::makeSource(points, revision, temperatureKelvin)));
}

inline terrainStream::SurfaceSet prepareTiles(const terrainDetail::Coverage& coverage,
                                              const terrainStream::SurfaceSet& previous = {}) {
    terrainStream::SurfaceSet next;
    for (std::int64_t column = 0; column < 8; ++column) {
        const voxelGrid::VoxelIndex lower{column * 32, 0, 0};
        auto tile = terrainStream::reuseSurface(previous, lower, coverage.source);
        if (!tile) {
            tile = std::make_shared<const terrainDetail::SurfaceTile>(
                terrainChecks::checked(terrainDetail::buildSurfaceTile(coverage, lower)));
        }
        require(terrainStream::addSurface(next, std::move(tile)), "surface transfer control was truncated");
    }
    return next;
}

} // namespace derivean::engine::test
