#include "camera/fn/FlightProjection.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/schema/CameraState.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>

namespace derivean::engine::camera {
namespace {
double tangentHalfHorizontal(const FlightView& view) {
    return view.tangentHalfVertical * view.viewport.widthPixels / view.viewport.heightPixels;
}

bool validProjection(const FlightView& view) {
    return view.viewport.widthPixels && view.viewport.heightPixels && view.tangentHalfVertical > 0 &&
           std::isfinite(view.tangentHalfVertical) && view.nearMeters > 0 && view.farMeters > view.nearMeters &&
           std::isfinite(view.farMeters);
}
} // namespace

std::expected<FlightView, std::string> projectFlight(const FlightState& state, const planetRun::Revision& revision,
                                                     FlightViewport viewport,
                                                     std::optional<world::Vector3Double> originMeters) {
    if (!validFlight(state) || !viewport.widthPixels || !viewport.heightPixels) {
        return std::unexpected("Flight projection requires a valid camera and a nonempty viewport.");
    }
    const auto eye = state.eyeMeters;
    const auto origin = originMeters.value_or(
        world::Vector3Double{std::floor(eye.coordinateX), std::floor(eye.coordinateY), std::floor(eye.coordinateZ)});
    const auto [forward, right] = flightSight(state);
    const auto up = world::computeCrossProduct(right, forward);
    const double tangent = std::tan(0.5 * CameraState{}.verticalFieldOfViewRadians);
    constexpr double nearMeters = voxelGrid::VoxelEdgeMeters / 8;
    const double farMeters = std::max(268'435'456., 2 * world::computeVectorLength(eye));
    if (!world::finitePosition(world::subtractVectors(eye, origin)) || !std::isfinite(farMeters)) {
        return std::unexpected("Flight projection exceeds coordinate range.");
    }
    return FlightView{revision,
                      eye,
                      origin,
                      forward,
                      right,
                      up,
                      state.outward,
                      tangent,
                      nearMeters,
                      farMeters,
                      viewport,
                      state.speedMetersPerSecond,
                      state.pitchRadians,
                      state.horizon,
                      state.right,
                      state.preferLocalHorizon};
}

FlightState flightState(const FlightView& view) {
    return {view.eyeMeters,
            view.horizon ? view.radialRight : view.right,
            view.outward,
            view.pitchRadians,
            view.speedMetersPerSecond,
            view.horizon,
            view.preferLocalHorizon};
}

std::optional<world::Vector3Double> clipPosition(const FlightView& view, world::Vector3Double positionMeters) {
    const auto displacement = world::subtractVectors(positionMeters, view.eyeMeters);
    const double depth = world::computeDotProduct(displacement, view.forward);
    if (!validProjection(view) || !(depth > 0)) {
        return std::nullopt;
    }
    // Same reversed depth endpoints as computeReversedZProjectionMatrix, with positive forward distance.
    const world::Vector3Double clip{
        world::computeDotProduct(displacement, view.right) / (depth * tangentHalfHorizontal(view)),
        world::computeDotProduct(displacement, view.up) / (depth * view.tangentHalfVertical),
        (view.nearMeters / depth) * ((view.farMeters - depth) / (view.farMeters - view.nearMeters))};
    return world::finitePosition(clip) ? std::optional{clip} : std::nullopt;
}

std::expected<voxelView::Ray, std::string> cameraRay(const FlightView& view, double horizontal, double vertical) {
    if (!validProjection(view) || !(horizontal >= 0 && horizontal <= 1 && vertical >= 0 && vertical <= 1)) {
        return std::unexpected("A flight ray requires a valid projection and coordinates in [0,1].");
    }
    const auto right = world::scaleVector(view.right, (2 * horizontal - 1) * tangentHalfHorizontal(view));
    const auto up = world::scaleVector(view.up, (1 - 2 * vertical) * view.tangentHalfVertical);
    const auto slope = world::addVectors(view.forward, world::addVectors(right, up));
    const auto offset = world::scaleVector(slope, view.nearMeters);
    const auto origin = world::addVectors(view.eyeMeters, offset);
    const auto relativeOrigin = world::addVectors(world::subtractVectors(view.eyeMeters, view.originMeters), offset);
    const double length = world::computeVectorLength(slope);
    const double distance = length * (view.farMeters - view.nearMeters);
    if (!(distance > 0) || !std::isfinite(distance) || !world::finitePosition(origin) ||
        !world::finitePosition(relativeOrigin)) {
        return std::unexpected("Flight ray exceeds coordinate range.");
    }
    return voxelView::Ray{origin, relativeOrigin, world::scaleVector(slope, 1 / length), distance};
}

std::expected<voxelView::Ray, std::string> pixelRay(const FlightView& view, std::uint32_t column, std::uint32_t row) {
    if (column >= view.viewport.widthPixels || row >= view.viewport.heightPixels) {
        return std::unexpected("Pixel is outside the flight viewport.");
    }
    return cameraRay(view, (column + 0.5) / view.viewport.widthPixels, (row + 0.5) / view.viewport.heightPixels);
}
} // namespace derivean::engine::camera
