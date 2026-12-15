#pragma once
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <expected>
#include <limits>
#include <span>
#include <string>

namespace derivean::simulation::hydrostatic {
[[nodiscard]] inline std::expected<world::SpatialLayout, std::string> boundingSpatialLayout(
    std::span<const world::MaterialVolume> volumes, double emptyMarginMeters = 0) {
    if (volumes.empty() || volumes.size() > std::numeric_limits<std::size_t>::max() / 27) {
        return std::unexpected("Spatial layout requires a representable nonempty volume collection");
    }
    if (!std::isfinite(emptyMarginMeters) || emptyMarginMeters < 0) {
        return std::unexpected("Spatial layout requires a finite nonnegative empty margin in meters");
    }
    auto coverage = world::volumeBounds(volumes.front());
    double widthMeters = 0;
    for (const auto& volume : volumes) {
        const auto bounds = world::volumeBounds(volume);
        for (const auto axis : world::coordinateAxes) {
            coverage.lowerMeters.*axis = std::min(coverage.lowerMeters.*axis, bounds.lowerMeters.*axis);
            coverage.upperMeters.*axis = std::max(coverage.upperMeters.*axis, bounds.upperMeters.*axis);
            widthMeters = std::max(widthMeters, bounds.upperMeters.*axis - bounds.lowerMeters.*axis);
        }
    }
    if (emptyMarginMeters > 0) {
        const world::Vector3Double margin{emptyMarginMeters, emptyMarginMeters, emptyMarginMeters};
        coverage.lowerMeters = world::subtractVectors(coverage.lowerMeters, margin);
        coverage.upperMeters = world::addVectors(coverage.upperMeters, margin);
    }
    if (!world::validBox(coverage) || !(widthMeters > 0) || !std::isfinite(widthMeters)) {
        return std::unexpected("Spatial layout exceeds the finite spatial index range");
    }
    return world::SpatialLayout{coverage, widthMeters, 27 * volumes.size()};
}
} // namespace derivean::simulation::hydrostatic
