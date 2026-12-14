#include "planet-motion/fn/MotionLayout.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::motion {
std::expected<world::SpatialLayout, MotionError> motionLayout(std::span<const world::MaterialVolume> volumes) {
    if (volumes.empty() || volumes.size() > std::numeric_limits<std::size_t>::max() / 27) {
        return std::unexpected(MotionError{"motion requires a representable nonempty index"});
    }
    auto coverage = world::volumeBounds(volumes.front());
    double widthMeters = 0;
    for (const auto& volume : volumes) {
        const auto bounds = world::volumeBounds(volume);
        for (auto axis : {&world::Vector3Double::coordinateX, &world::Vector3Double::coordinateY,
                          &world::Vector3Double::coordinateZ}) {
            coverage.lowerMeters.*axis = std::min(coverage.lowerMeters.*axis, bounds.lowerMeters.*axis);
            coverage.upperMeters.*axis = std::max(coverage.upperMeters.*axis, bounds.upperMeters.*axis);
            widthMeters = std::max(widthMeters, bounds.upperMeters.*axis - bounds.lowerMeters.*axis);
        }
    }
    // As in the initial geometry, at most two cells per axis plus a spare at a rounded plane.
    if (!world::validBox(coverage) || !(widthMeters > 0) || !std::isfinite(widthMeters)) {
        return std::unexpected(MotionError{"motion exceeds the finite spatial index range"});
    }
    return world::SpatialLayout{coverage, widthMeters, 27 * volumes.size()};
}
} // namespace derivean::simulation::motion
