#include "material-geometry/fn/IntersectVolumeMoments.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/ExactVector.hpp"
#include "material-geometry/fn/IntegrateVolumeFaces.hpp"
#include "material-geometry/fn/IntersectVolumeMomentsExact.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/ExactIntersectionVertex.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/ExactVolumeIntersection.hpp"
#include "material-geometry/schema/ExactVolumeMoments.hpp"
#include "material-geometry/schema/IntersectionVertex.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "material-geometry/schema/VolumeIntersection.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <bitset>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace derivean::world {
namespace {
using Rational = boost::multiprecision::cpp_rational;

struct HalfSpace {
    ExactVector inward;
    Integer offset;
};

ExactVector difference(const ExactVector& point, const ExactVector& origin) {
    return {point[0] - origin[0], point[1] - origin[1], point[2] - origin[2]};
}

// Constraints have the form inward dot point >= offset in the common integer frame.
auto sourcePlanes(const std::array<ExactVector, 4>& corners) {
    std::array<HalfSpace, 4> planes;
    for (std::size_t opposite = 0; opposite < corners.size(); ++opposite) {
        const auto& origin = corners[(opposite + 1) % 4];
        const auto first = difference(corners[(opposite + 2) % 4], origin);
        const auto second = difference(corners[(opposite + 3) % 4], origin);
        auto inward = exactNormal(first, second);
        if (projection(inward, difference(corners[opposite], origin)) < 0) {
            for (auto& component : inward) {
                component = -component;
            }
        }
        auto offset = projection(inward, origin);
        planes[opposite] = {std::move(inward), std::move(offset)};
    }
    return planes;
}

void appendVertex(std::vector<ExactIntersectionVertex>& vertices, std::span<const HalfSpace> planes, std::size_t first,
                  std::size_t second, std::size_t third, const Rational& scale) {
    const auto& firstPlane = planes[first];
    const auto& secondPlane = planes[second];
    const auto& thirdPlane = planes[third];
    const auto firstCross = exactNormal(secondPlane.inward, thirdPlane.inward);
    Integer denominator = projection(firstPlane.inward, firstCross);
    if (denominator == 0) {
        return;
    }
    const auto secondCross = exactNormal(thirdPlane.inward, firstPlane.inward);
    const auto thirdCross = exactNormal(firstPlane.inward, secondPlane.inward);
    const int sign = denominator.sign();
    denominator *= sign;
    ExactVector numerator;
    for (std::size_t axis = 0; axis < numerator.size(); ++axis) {
        numerator[axis] = sign * (firstPlane.offset * firstCross[axis] + secondPlane.offset * secondCross[axis] +
                                  thirdPlane.offset * thirdCross[axis]);
    }

    std::bitset<10> incident;
    for (std::size_t plane = 0; plane < planes.size(); ++plane) {
        const Integer difference = projection(planes[plane].inward, numerator) - planes[plane].offset * denominator;
        if (difference < 0) {
            return;
        }
        incident[plane] = difference == 0;
    }
    // A vertex has at least three independent incident planes. The complete
    // incident mask identifies it even when several triples meet there.
    if (std::ranges::any_of(vertices, [&](const auto& vertex) {
            return vertex.planes == incident;
        })) {
        return;
    }
    ExactPosition position;
    for (std::size_t axis = 0; axis < position.size(); ++axis) {
        position[axis] = Rational(numerator[axis], denominator) * scale;
    }
    vertices.push_back({std::move(position), incident});
}

std::optional<IntersectionVertex> enclosedVertex(const ExactPosition& position) {
    IntersectionVertex vertex;
    for (std::size_t axis = 0; axis < coordinateAxes.size(); ++axis) {
        const auto coordinate = coordinateAxes[axis];
        const double nearest = roundRationalToBinary64(position[axis]);
        if (!std::isfinite(nearest)) {
            return std::nullopt;
        }
        const auto rounded = rationalCoordinate(nearest);
        constexpr double infinity = std::numeric_limits<double>::infinity();
        vertex.positionMeters.*coordinate = nearest;
        vertex.lowerMeters.*coordinate = rounded > position[axis] ? std::nextafter(nearest, -infinity) : nearest;
        vertex.upperMeters.*coordinate = rounded < position[axis] ? std::nextafter(nearest, infinity) : nearest;
    }
    if (!finitePosition(vertex.lowerMeters) || !finitePosition(vertex.upperMeters)) {
        return std::nullopt;
    }
    return vertex;
}

Vector3Double roundedPosition(const ExactPosition& position) {
    return {roundRationalToBinary64(position[0]), roundRationalToBinary64(position[1]),
            roundRationalToBinary64(position[2])};
}

std::optional<VolumeIntersection> roundIntersection(const ExactVolumeMoments& moments,
                                                    std::span<const ExactPosition> vertices) {
    VolumeIntersection result;
    result.volumeCubicMeters = roundRationalToBinary64(moments.volumeCubicMeters);
    result.firstMomentMetersToFourth = roundedPosition(moments.firstMomentMetersToFourth);
    if (!std::isfinite(result.volumeCubicMeters) || (result.volumeCubicMeters == 0 && moments.volumeCubicMeters != 0) ||
        !finitePosition(result.firstMomentMetersToFourth)) {
        return std::nullopt;
    }
    for (std::size_t row = 0; row < moments.secondMomentMetersToFifth.size(); ++row) {
        result.secondMomentMetersToFifth[row] = roundedPosition(moments.secondMomentMetersToFifth[row]);
        if (!finitePosition(result.secondMomentMetersToFifth[row])) {
            return std::nullopt;
        }
    }
    result.vertices.reserve(vertices.size());
    for (const auto& vertex : vertices) {
        const auto enclosed = enclosedVertex(vertex);
        if (!enclosed) {
            return std::nullopt;
        }
        result.vertices.push_back(*enclosed);
    }
    return result;
}
} // namespace

std::optional<ExactVolumeIntersection> intersectVolumeMomentsExact(const MaterialVolume& volume, SpaceBox box,
                                                                   Vector3Double originMeters) {
    if (!finitePosition(originMeters) || !finitePosition(box.lowerMeters) || !finitePosition(box.upperMeters) ||
        !boxesOverlap(box, box, true) || !std::ranges::all_of(volume.cornersMeters, finitePosition)) {
        return std::nullopt;
    }
    const auto& corners = volume.cornersMeters;
    if (orientationSign({corners[0], corners[1]}, {corners[0], corners[2]}, {corners[0], corners[3]}) == 0) {
        return std::nullopt;
    }
    const auto bounds = volumeBounds(volume);
    if (!boxesOverlap(bounds, box, true)) {
        return ExactVolumeIntersection{};
    }

    SpaceBox overlap;
    for (auto axis : coordinateAxes) {
        overlap.lowerMeters.*axis = std::max(bounds.lowerMeters.*axis, box.lowerMeters.*axis);
        overlap.upperMeters.*axis = std::min(bounds.upperMeters.*axis, box.upperMeters.*axis);
    }
    const int exponent = commonExponent(
        {corners[0], corners[1], corners[2], corners[3], originMeters, overlap.lowerMeters, overlap.upperMeters});
    const int spacing = exponent - std::numeric_limits<double>::digits;
    const Rational scale(powerOfTwo(std::max(spacing, 0)), powerOfTwo(std::max(-spacing, 0)));
    std::array<ExactVector, 4> localCorners;
    for (std::size_t index = 0; index < corners.size(); ++index) {
        localCorners[index] = relativePosition(corners[index], originMeters, exponent);
    }
    const auto source = sourcePlanes(localCorners);
    std::array<HalfSpace, 10> planes;
    std::ranges::copy(source, planes.begin());
    std::size_t planeCount = source.size();
    const auto lower = relativePosition(overlap.lowerMeters, originMeters, exponent);
    const auto upper = relativePosition(overlap.upperMeters, originMeters, exponent);
    for (std::size_t axis = 0; axis < coordinateAxes.size(); ++axis) {
        const auto coordinate = coordinateAxes[axis];
        // Redundant and coincident box planes do not add a facet.
        if (box.lowerMeters.*coordinate > bounds.lowerMeters.*coordinate) {
            planes[planeCount].inward[axis] = 1;
            planes[planeCount++].offset = lower[axis];
        }
        if (box.upperMeters.*coordinate < bounds.upperMeters.*coordinate) {
            planes[planeCount].inward[axis] = -1;
            planes[planeCount++].offset = -upper[axis];
        }
    }
    const std::span activePlanes(planes.data(), planeCount);
    std::vector<ExactIntersectionVertex> vertices;
    // Every extreme vertex of the closed bounded support is the unique
    // solution of three independent active plane equations (Cramer's rule).
    for (std::size_t first = 0; first + 2 < planeCount; ++first) {
        for (std::size_t second = first + 1; second + 1 < planeCount; ++second) {
            for (std::size_t third = second + 1; third < planeCount; ++third) {
                appendVertex(vertices, activePlanes, first, second, third, scale);
            }
        }
    }
    std::array<std::size_t, 10> droppedAxes;
    for (std::size_t plane = 0; plane < planeCount; ++plane) {
        const auto& inward = planes[plane].inward;
        const auto nonzero = std::ranges::find_if(inward, [](const Integer& component) {
            return component != 0;
        });
        droppedAxes[plane] = static_cast<std::size_t>(nonzero - inward.begin());
    }
    ExactVolumeIntersection result{integrateVolumeFaces(vertices, {droppedAxes.data(), planeCount}), {}};
    result.vertices.reserve(vertices.size());
    for (auto& vertex : vertices) {
        result.vertices.push_back(std::move(vertex.position));
    }
    return result;
}

std::optional<VolumeIntersection> intersectVolumeMoments(const MaterialVolume& volume, SpaceBox box,
                                                         Vector3Double originMeters) {
    const auto exact = intersectVolumeMomentsExact(volume, box, originMeters);
    if (!exact) {
        return std::nullopt;
    }
    return roundIntersection(exact->moments, exact->vertices);
}
} // namespace derivean::world
