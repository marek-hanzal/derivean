#include "terrain-selection/fn/Visibility.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainDetail {
namespace {
// A face of the majority projection lies within one voxel diagonal of the S01 exterior (docs/voxel-grid.md).
constexpr double diagonalMeters = std::numbers::sqrt3 * voxelGrid::VoxelEdgeMeters;

bool orthonormal(const camera::FlightView& view) {
    constexpr double tolerance = 1e-10;
    const auto unit = [](world::Vector3Double vector) {
        return std::abs(world::computeVectorLengthSquared(vector) - 1) <= tolerance;
    };
    return unit(view.forward) && unit(view.right) && unit(view.up) &&
           std::abs(world::computeDotProduct(view.forward, view.right)) <= tolerance &&
           std::abs(world::computeDotProduct(view.forward, view.up)) <= tolerance &&
           std::abs(world::computeDotProduct(view.right, view.up)) <= tolerance;
}

double distance(VisibilityPlane plane, world::Vector3Double fromEye) {
    return world::computeDotProduct(plane.inward, fromEye) + plane.offsetMeters;
}
} // namespace

std::expected<Visibility, std::string> visibility(const camera::FlightView& view) {
    if (!world::finitePosition(view.eyeMeters) || !world::finitePosition(view.originMeters) || !orthonormal(view) ||
        !view.viewport.widthPixels || !view.viewport.heightPixels || !(view.nearMeters > 0) ||
        !(view.farMeters > view.nearMeters) || !std::isfinite(view.farMeters) || !(view.tangentHalfVertical > 0)) {
        return std::unexpected("Invalid flight terrain projection");
    }
    const auto vertical = view.tangentHalfVertical;
    const auto horizontal = vertical * view.viewport.widthPixels / view.viewport.heightPixels;
    const auto focalLength = view.viewport.heightPixels / (2 * vertical);
    // Hoppe (1997), screen-space geometric error. For pinhole projection f*(x,y)/z the largest
    // singular value is f*sqrt(1+(x/z)^2+(y/z)^2)/z. Include the corner, not just the optical axis.
    const auto scale = voxelGrid::VoxelEdgeMeters * focalLength * std::hypot(1., horizontal, vertical);
    if (!std::isfinite(scale) || !(scale > 0) || !std::isfinite(horizontal)) {
        return std::unexpected("Unrepresentable terrain pixel scale");
    }
    const auto side = [&](world::Vector3Double lateral, double slope) {
        const auto inward = world::addVectors(world::scaleVector(view.forward, std::abs(slope)),
                                              world::scaleVector(lateral, std::copysign(1., slope)));
        return VisibilityPlane{world::scaleVector(inward, 1 / std::hypot(1., slope)), diagonalMeters};
    };
    constexpr double halfSide = surfaceEdgeVoxels * voxelGrid::VoxelEdgeMeters / 2;
    const auto halfDepth = halfSide * (std::abs(view.forward.coordinateX) + std::abs(view.forward.coordinateY) +
                                       std::abs(view.forward.coordinateZ));
    return Visibility{view.eyeMeters,
                      {side(view.right, horizontal), side(view.right, -horizontal), side(view.up, vertical),
                       side(view.up, -vertical), VisibilityPlane{view.forward, diagonalMeters - view.nearMeters},
                       VisibilityPlane{world::scaleVector(view.forward, -1), view.farMeters + diagonalMeters}},
                      focalLength,
                      scale,
                      halfDepth};
}

bool visible(const Visibility& view, world::SpaceBox bounds) {
    const auto relative = world::relativeBox(bounds, view.eyeMeters);
    for (const auto& plane : view.planes) {
        auto furthest = relative.lowerMeters;
        for (auto axis : world::coordinateAxes) {
            if (plane.inward.*axis > 0) {
                furthest.*axis = relative.upperMeters.*axis;
            }
        }
        if (distance(plane, furthest) < 0) {
            return false;
        }
    }
    return true;
}

std::vector<world::Vector3Double> detailPolygon(const Visibility& view, const Triangle& triangle,
                                                double minimumEdgePixels) {
    // Sutherland and Hodgman (credits.md). Clip only for detail requests. These vertices never reach the renderer.
    auto planes = view.planes;
    auto& limit = planes.back();
    limit.offsetMeters = std::min(limit.offsetMeters, view.edgeScalePixelMeters / minimumEdgePixels + diagonalMeters);
    std::vector<world::Vector3Double> polygon;
    polygon.reserve(9);
    for (const auto vertex : triangle.cornersMeters) {
        polygon.push_back(world::subtractVectors(vertex, view.eyeMeters));
    }
    return clipForSelection(std::move(polygon), planes);
}

std::vector<world::Vector3Double> clipForSelection(std::vector<world::Vector3Double> polygon,
                                                   std::span<const VisibilityPlane> planes) {
    if (polygon.empty()) {
        return {};
    }
    std::vector<world::Vector3Double> next;
    next.reserve(9);
    for (const auto& plane : planes) {
        auto previous = polygon.back();
        auto prior = distance(plane, previous);
        for (const auto current : polygon) {
            const auto value = distance(plane, current);
            if ((prior < 0 && value > 0) || (prior > 0 && value < 0)) {
                const auto edge = world::subtractVectors(current, previous);
                next.push_back(world::addVectors(previous, world::scaleVector(edge, prior / (prior - value))));
            }
            if (value >= 0) {
                next.push_back(current);
            }
            previous = current;
            prior = value;
        }
        if (next.empty()) {
            return {};
        }
        polygon.swap(next);
        next.clear();
    }
    return polygon;
}
} // namespace derivean::engine::terrainDetail
