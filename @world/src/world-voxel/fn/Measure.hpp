#pragma once

#include "world-grid/fn/Panel.hpp"
#include "world-volume/schema/VolumeBounds.hpp"
#include "world-voxel/schema/MetricCube.hpp"

namespace derivean::world::intersection {

inline double extent(const MetricCube& cube, int axis) noexcept {
    double sum = 0.;
    for (auto direction : cube.axes) {
        sum += std::abs(projectAxis(direction, axis));
    }
    return sum * cube.edgeMeters * 0.5;
}

double cartesianVolume(const MetricCube& cube, const VolumeBounds& bounds);
double panelVolume(const WorldGrid& grid, const MetricCube& cube, std::uint32_t block, const VolumeBounds& bounds);
double exteriorVolume(const WorldGrid& grid, const MetricCube& cube);

} // namespace derivean::world::intersection
