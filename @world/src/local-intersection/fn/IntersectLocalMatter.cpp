#include "local-intersection/fn/IntersectLocalMatter.hpp"
#include "local-intersection/fn/ClipConvexVolume.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>

namespace derivean::world {
namespace {
LocalMatterPlane localPlane(const BoundaryPlane& boundary, int interiorOrientation, Vector3Double originMeters) {
    const auto& corners = boundary.cornersMeters;
    const auto inequality = preciseCartesianInequality(corners, originMeters, interiorOrientation);
    const Vector3Double inward{inequality.horizontal, inequality.vertical, inequality.changePerMeter};
    std::size_t dominant = 0;
    for (std::size_t axis = 1; axis < coordinateAxes.size(); ++axis) {
        if (std::abs(inward.*coordinateAxes[axis]) > std::abs(inward.*coordinateAxes[dominant])) {
            dominant = axis;
        }
    }
    const auto coordinate = coordinateAxes[dominant];
    const double scale = std::abs(inward.*coordinate);
    const bool coordinatePlane =
        corners[0].*coordinate == corners[1].*coordinate && corners[0].*coordinate == corners[2].*coordinate;
    return {{inward.coordinateX / scale, inward.coordinateY / scale, inward.coordinateZ / scale},
            inequality.offset / scale,
            dominant,
            interiorOrientation,
            coordinatePlane};
}

double evaluationRoundoff(const LocalMatterPlane& plane, Vector3Double point) {
    const auto scale = std::abs(plane.offsetMeters) + std::abs(plane.inward.coordinateX * point.coordinateX) +
                       std::abs(plane.inward.coordinateY * point.coordinateY) +
                       std::abs(plane.inward.coordinateZ * point.coordinateZ);
    return 16 * std::numeric_limits<double>::epsilon() * scale;
}

int boxCornerSide(const LocalMatterPlane& plane, const BoundaryPlane& boundary, Vector3Double localCorner,
                  Vector3Double planetCorner) {
    if (plane.coordinatePlane) {
        const auto coordinate = coordinateAxes[plane.dominantAxis];
        const double value =
            plane.inward.*coordinate * (planetCorner.*coordinate - boundary.cornersMeters[0].*coordinate);
        return (value > 0) - (value < 0);
    }
    const double value = evaluateLocalPlane(plane, localCorner);
    if (std::abs(value) > evaluationRoundoff(plane, localCorner)) {
        return value > 0 ? 1 : -1;
    }
    const auto& corners = boundary.cornersMeters;
    return plane.interiorOrientation *
           orientationSign({corners[0], corners[1]}, {corners[0], corners[2]}, {corners[0], planetCorner});
}

Vector3Double extremalCorner(const LocalMatterPlane& plane, SpaceBox box, bool maximum) {
    auto result = box.lowerMeters;
    for (auto coordinate : coordinateAxes) {
        if ((plane.inward.*coordinate > 0) == maximum) {
            result.*coordinate = box.upperMeters.*coordinate;
        }
    }
    return result;
}
} // namespace

LocalMatterVolume localMatterVolume(std::uint32_t point, const MaterialVolume& volume, SpaceBox bounds,
                                    Vector3Double originMeters) {
    const auto boundaries = volumePlanes(volume);
    std::array<LocalMatterPlane, 4> localPlanes;
    for (std::size_t index = 0; index < boundaries.size(); ++index) {
        const auto& boundary = boundaries[index];
        const auto& corners = boundary.cornersMeters;
        const int interiorOrientation = orientationSign({corners[0], corners[1]}, {corners[0], corners[2]},
                                                        {corners[0], volume.cornersMeters[index]});
        localPlanes[index] = localPlane(boundary, interiorOrientation, originMeters);
    }
    return {point, bounds, materialVolumeCubicMeters(volume), boundaries, localPlanes};
}

double intersectLocalMatter(const LocalMatterVolume& prepared, const MaterialVolume& volume, SpaceBox planetBox,
                            SpaceBox localBox) {
    if (!boxesOverlap(planetBox, prepared.bounds, false)) {
        return 0;
    }
    if (containsBox(planetBox, prepared.bounds)) {
        return prepared.cubicMeters;
    }
    std::array<LocalMatterPlane, 4> cuts;
    std::size_t count = 0;
    for (std::size_t index = 0; index < prepared.localPlanes.size(); ++index) {
        const auto& plane = prepared.localPlanes[index];
        const auto& boundary = prepared.boundaries[index];
        const auto minimum = extremalCorner(plane, localBox, false);
        if (boxCornerSide(plane, boundary, minimum, extremalCorner(plane, planetBox, false)) >= 0) {
            continue;
        }
        const auto maximum = extremalCorner(plane, localBox, true);
        if (boxCornerSide(plane, boundary, maximum, extremalCorner(plane, planetBox, true)) <= 0) {
            return 0;
        }
        // The clipped polyhedron must have identical inputs in the voxel's owner and in any halo.
        if (plane.coordinatePlane) {
            const auto coordinate = coordinateAxes[plane.dominantAxis];
            auto anchored = plane;
            anchored.offsetMeters =
                plane.inward.*coordinate * (planetBox.lowerMeters.*coordinate - boundary.cornersMeters[0].*coordinate);
            cuts[count++] = anchored;
        } else {
            cuts[count++] = localPlane(boundary, plane.interiorOrientation, planetBox.lowerMeters);
        }
    }
    const double queryCubicMeters = boxVolume(planetBox);
    if (count == 0) {
        return queryCubicMeters;
    }
    const auto canonicalBox = relativeBox(planetBox, planetBox.lowerMeters);
    const double intersection = clipConvexVolume(canonicalBox, {cuts.data(), count});
    const double limit = std::min(queryCubicMeters, prepared.cubicMeters);
    const double roundoffVolume = limit * (64 * std::numeric_limits<double>::epsilon());
    if (intersection > roundoffVolume && intersection <= limit) {
        return intersection;
    }
    // Edge axes can prove disjointness even when no individual face does (Eberly, credits.md).
    if (intersection <= roundoffVolume && separatedByBoxEdge(volume, planetBox)) {
        return 0;
    }
    // A small positive fragment or a tangency may involve different supporting edges.
    // Use S01's checked arithmetic for this case and for results outside the analytic bound.
    return intersectVolume(volume, planetBox);
}
} // namespace derivean::world
