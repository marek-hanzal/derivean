#include "material-geometry/fn/IntersectVolumeMoments.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/IntersectVolumeMomentsExact.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/ExactVolumeMoments.hpp"
#include "material-geometry/schema/IntersectionVertex.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "material-geometry/schema/VolumeIntersection.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>

namespace derivean::world {
namespace {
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
        const auto& exactRow = moments.secondMomentMetersToFifth[row];
        const auto roundedRow = roundedPosition(exactRow);
        if (!finitePosition(roundedRow) || (roundedRow.*coordinateAxes[row] == 0 && exactRow[row] > 0)) {
            return std::nullopt;
        }
        result.secondMomentMetersToFifth[row] = roundedRow;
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

std::optional<VolumeIntersection> intersectVolumeMoments(const MaterialVolume& volume, SpaceBox box,
                                                         Vector3Double originMeters) {
    const auto exact = intersectVolumeMomentsExact(volume, box, originMeters);
    if (!exact) {
        return std::nullopt;
    }
    return roundIntersection(exact->moments, exact->vertices);
}
} // namespace derivean::world
