#pragma once
#include "terrain-detail/TerrainControls.hpp"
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
} // namespace derivean::engine::test
