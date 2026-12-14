#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <limits>

namespace derivean::engine::voxelView {
namespace {
world::Vector3Double absoluteVector(world::Vector3Double vector) {
    return {std::abs(vector.coordinateX), std::abs(vector.coordinateY), std::abs(vector.coordinateZ)};
}

world::Vector3Double roundedOutward(world::Vector3Double positionMeters, double limit) {
    return {std::nextafter(positionMeters.coordinateX, limit), std::nextafter(positionMeters.coordinateY, limit),
            std::nextafter(positionMeters.coordinateZ, limit)};
}
} // namespace

world::Vector3Double clipPosition(const Projection& projection, world::Vector3Double positionMeters) {
    return clipRelativePosition(projection, world::subtractVectors(positionMeters, projection.originMeters));
}

world::Vector3Double clipRelativePosition(const Projection& projection, world::Vector3Double positionRelativeMeters) {
    const auto centered = world::subtractVectors(positionRelativeMeters, projection.centerRelativeMeters);
    return {2 * world::computeDotProduct(centered, projection.right) / projection.widthMeters,
            2 * world::computeDotProduct(centered, projection.up) / projection.heightMeters,
            0.5 - world::computeDotProduct(centered, projection.towardCamera) / projection.depthMeters};
}

std::expected<Ray, std::string> cameraRay(const Projection& projection, double horizontal, double vertical) {
    if (!(horizontal >= 0 && horizontal <= 1 && vertical >= 0 && vertical <= 1)) {
        return std::unexpected("local view coordinates must be in [0,1]");
    }
    const auto screenRight = world::scaleVector(projection.right, (horizontal - 0.5) * projection.widthMeters);
    const auto screenUp = world::scaleVector(projection.up, (0.5 - vertical) * projection.heightMeters);
    const auto nearOffset = world::scaleVector(projection.towardCamera, projection.depthMeters / 2);
    const auto relativeOrigin = world::addVectors(
        projection.centerRelativeMeters, world::addVectors(nearOffset, world::addVectors(screenRight, screenUp)));
    return Ray{world::addVectors(projection.originMeters, relativeOrigin), relativeOrigin,
               world::scaleVector(projection.towardCamera, -1), projection.depthMeters};
}

std::expected<Ray, std::string> pixelRay(const Projection& projection, std::uint32_t column, std::uint32_t row) {
    if (column >= projection.widthPixels || row >= projection.heightPixels) {
        return std::unexpected("pixel is outside the local viewport");
    }
    return cameraRay(projection, (column + 0.5) / projection.widthPixels, (row + 0.5) / projection.heightPixels);
}

world::SpaceBox visibleBounds(const Projection& projection) {
    const auto extentRight = world::scaleVector(absoluteVector(projection.right), projection.widthMeters / 2);
    const auto extentUp = world::scaleVector(absoluteVector(projection.up), projection.heightMeters / 2);
    const auto extentDepth = world::scaleVector(absoluteVector(projection.towardCamera), projection.depthMeters / 2);
    constexpr double infinity = std::numeric_limits<double>::infinity();
    // Cover rounding in the local support sum and then in its conversion to planet coordinates.
    const double marginMeters = 16 * std::numeric_limits<double>::epsilon() *
                                (projection.widthMeters + projection.heightMeters + projection.depthMeters);
    const auto extents = world::addVectors(world::addVectors(extentRight, extentUp),
                                           world::addVectors(extentDepth, {marginMeters, marginMeters, marginMeters}));
    const auto lower =
        world::addVectors(projection.originMeters, world::subtractVectors(projection.centerRelativeMeters, extents));
    const auto upper =
        world::addVectors(projection.originMeters, world::addVectors(projection.centerRelativeMeters, extents));
    return {roundedOutward(lower, -infinity), roundedOutward(upper, infinity)};
}
} // namespace derivean::engine::voxelView
