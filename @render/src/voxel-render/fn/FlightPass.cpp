#include "voxel-render/fn/FlightPass.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-render/fn/MakeVoxelLighting.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <limits>

namespace derivean::render {
std::optional<SDL_Rect> flightViewport(const engine::camera::FlightView& view, unsigned widthPixels,
                                       unsigned heightPixels) {
    const auto [left, top, width, height] = view.viewport;
    if (!width || !height || widthPixels > std::numeric_limits<int>::max() ||
        heightPixels > std::numeric_limits<int>::max() || left >= widthPixels || top >= heightPixels ||
        width > widthPixels - left || height > heightPixels - top) {
        return std::nullopt;
    }
    return SDL_Rect{static_cast<int>(left), static_cast<int>(top), static_cast<int>(width), static_cast<int>(height)};
}

std::optional<FlightPassCamera> flightPassCamera(const engine::camera::FlightView& view,
                                                 world::Vector3Double originMeters) {
    if (!(view.nearMeters > 0 && view.farMeters > view.nearMeters && view.tangentHalfVertical > 0) ||
        !std::isfinite(view.farMeters) || !std::isfinite(view.tangentHalfVertical) || !view.viewport.widthPixels ||
        !view.viewport.heightPixels) {
        return std::nullopt;
    }
    const auto eyeFromOrigin = world::subtractVectors(view.eyeMeters, view.originMeters);
    const auto anchorFromOrigin = world::subtractVectors(originMeters, view.originMeters);
    const auto offset = world::subtractVectors(anchorFromOrigin, eyeFromOrigin);
    const double vertical = 1 / view.tangentHalfVertical;
    const double horizontal = vertical * view.viewport.heightPixels / view.viewport.widthPixels;
    // With positive forward distance d and clip W = d, Z/W = slope + offset / d.
    // The two endpoint constraints are Z/W = 1 at near and 0 at far.
    const double slope = -view.nearMeters / (view.farMeters - view.nearMeters);
    const double intercept = -view.farMeters * slope;
    const FlightPassCamera camera{passComponents(offset, engine::voxelGrid::VoxelEdgeMeters),
                                  passComponents(world::scaleVector(view.right, horizontal), slope),
                                  passComponents(world::scaleVector(view.up, vertical), intercept),
                                  passComponents(view.forward, 0)};
    if (!finiteComponents(camera.originFromEyeAndEdge) || !finiteComponents(camera.horizontalAndDepthSlope) ||
        !finiteComponents(camera.verticalAndDepthOffset) || !finiteComponents(camera.forward) ||
        !(camera.verticalAndDepthOffset[3] > 0)) {
        return std::nullopt;
    }
    return camera;
}
} // namespace derivean::render
