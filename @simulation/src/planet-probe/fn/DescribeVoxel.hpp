#pragma once

#include "planet-probe/fn/DescribeAddress.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeVoxel(const world::WorldGrid& grid, const world::VolumePartition& partition,
                                                  const world::MetricCube& cube) {
    const auto intersection = world::intersectCube(grid, partition, cube);
    if (!intersection) {
        return nullptr;
    }
    const auto coordinates = [](const world::Vector3Double& vector) {
        return nlohmann::json::array({vector.coordinateX, vector.coordinateY, vector.coordinateZ});
    };
    auto parts = nlohmann::json::array();
    for (const auto& part : intersection->parts) {
        parts.push_back({{"address", describeAddress(part.address)}, {"volumeCubicMeters", part.volumeCubicMeters}});
    }
    return {{"centerMeters", coordinates(cube.centerMeters)},
            {"axes", {coordinates(cube.axes[0]), coordinates(cube.axes[1]), coordinates(cube.axes[2])}},
            {"edgeMeters", cube.edgeMeters},
            {"volumeCubicMeters", cube.edgeMeters * cube.edgeMeters * cube.edgeMeters},
            {"parts", std::move(parts)},
            {"outsideCubicMeters", intersection->outsideCubicMeters},
            {"closureErrorCubicMeters", intersection->closureErrorCubicMeters}};
}

} // namespace derivean::simulation::planet
