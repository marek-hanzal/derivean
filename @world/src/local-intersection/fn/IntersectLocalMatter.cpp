#include "local-intersection/fn/IntersectLocalMatter.hpp"
#include "local-intersection/fn/ClipConvexVolume.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <utility>

namespace derivean::world {
namespace {
ExactLocalMatterPlane exactPlane(const std::array<Vector3Double, 3>& corners, int interiorOrientation) {
    const int coordinateExponent = commonExponent({corners[0], corners[1], corners[2]});
    auto normal = exactNormal(relativePosition(corners[1], corners[0], coordinateExponent),
                              relativePosition(corners[2], corners[0], coordinateExponent));
    std::size_t dominant = 0;
    for (std::size_t axis = 0; axis < coordinateAxes.size(); ++axis) {
        normal[axis] *= interiorOrientation;
        if (abs(normal[axis]) > abs(normal[dominant])) {
            dominant = axis;
        }
    }
    const Integer magnitude = abs(normal[dominant]);
    const int dominantExponent = static_cast<int>(boost::multiprecision::msb(magnitude));
    const double dominantSignificand = scaledInteger(magnitude, dominantExponent);
    Integer offset = -projection(normal, relativePosition(corners[0], {}, coordinateExponent));
    return {std::move(normal), std::move(offset), coordinateExponent, dominant, dominantExponent, dominantSignificand};
}

double offsetAt(const LocalMatterPlane& plane, const ExactLocalMatterPlane& exact, Vector3Double faceCorner,
                Vector3Double originMeters) {
    if (plane.coordinatePlane) {
        const auto coordinate = coordinateAxes[plane.dominantAxis];
        return plane.inward.*coordinate * (originMeters.*coordinate - faceCorner.*coordinate);
    }
    // The integer normal's scale cancels from the ratio. Translate the cached plane before rounding.
    const int exponent = std::min(exact.coordinateExponent, commonExponent({originMeters}));
    Integer numerator = projection(exact.inward, relativePosition(originMeters, {}, exponent));
    const int shift = exact.coordinateExponent - exponent;
    numerator += shift == 0 ? exact.offset : exact.offset * powerOfTwo(shift);
    if (numerator == 0) {
        return 0;
    }
    const int numeratorExponent = static_cast<int>(boost::multiprecision::msb(abs(numerator)));
    const double significand = scaledInteger(numerator, numeratorExponent) / exact.dominantSignificand;
    return std::ldexp(significand,
                      numeratorExponent - exact.dominantExponent + exponent - std::numeric_limits<double>::digits);
}

LocalMatterPlane localPlane(const ExactLocalMatterPlane& exact, int interiorOrientation) {
    const auto coefficient = [&](std::size_t axis) {
        return scaledInteger(exact.inward[axis], exact.dominantExponent) / exact.dominantSignificand;
    };
    const auto dominant = exact.dominantAxis;
    const bool coordinatePlane = exact.inward[(dominant + 1) % coordinateAxes.size()] == 0 &&
                                 exact.inward[(dominant + 2) % coordinateAxes.size()] == 0;
    return {{coefficient(0), coefficient(1), coefficient(2)}, 0, dominant, interiorOrientation, coordinatePlane};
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
    std::array<ExactLocalMatterPlane, 4> exactPlanes;
    for (std::size_t index = 0; index < boundaries.size(); ++index) {
        const auto& boundary = boundaries[index];
        const auto& corners = boundary.cornersMeters;
        const int interiorOrientation = orientationSign({corners[0], corners[1]}, {corners[0], corners[2]},
                                                        {corners[0], volume.cornersMeters[index]});
        auto& exact = exactPlanes[index];
        exact = exactPlane(corners, interiorOrientation);
        auto& plane = localPlanes[index];
        plane = localPlane(exact, interiorOrientation);
        plane.offsetMeters = offsetAt(plane, exact, corners[0], originMeters);
    }
    return {point, bounds, materialVolumeCubicMeters(volume), boundaries, localPlanes, std::move(exactPlanes)};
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
        auto anchored = plane;
        anchored.offsetMeters =
            offsetAt(plane, prepared.exactPlanes[index], boundary.cornersMeters[0], planetBox.lowerMeters);
        cuts[count++] = anchored;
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
