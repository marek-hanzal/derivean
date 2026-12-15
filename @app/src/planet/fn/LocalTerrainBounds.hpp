#pragma once
#include "voxel-view/schema/Ray.hpp"
#include <algorithm>

namespace derivean::application {
[[nodiscard]] inline bool intersectLocalTerrainBox(const engine::voxelView::Ray& ray, world::Vector3Double lower,
                                                   world::Vector3Double upper, double padding, double& entry,
                                                   double& exit) {
    entry = 0;
    exit = ray.maximumDistanceMeters;
    const auto clip = [&](double minimum, double maximum, double origin, double direction) {
        const double nearSide = (minimum - origin) - padding;
        const double farSide = (maximum - origin) + padding;
        if (direction == 0) {
            return nearSide <= 0 && farSide >= 0;
        }
        const double first = nearSide / direction;
        const double last = farSide / direction;
        entry = std::max(entry, std::min(first, last));
        exit = std::min(exit, std::max(first, last));
        return exit >= entry;
    };
    return clip(lower.coordinateX, upper.coordinateX, ray.originMeters.coordinateX, ray.direction.coordinateX) &&
           clip(lower.coordinateY, upper.coordinateY, ray.originMeters.coordinateY, ray.direction.coordinateY) &&
           clip(lower.coordinateZ, upper.coordinateZ, ray.originMeters.coordinateZ, ray.direction.coordinateZ);
}
} // namespace derivean::application
