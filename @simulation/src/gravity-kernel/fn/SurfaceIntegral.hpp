#pragma once

#include "gravity/schema/GravitySample.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "world-time/fn/ExactSum.hpp"
#include <array>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>

namespace derivean::simulation::gravity::kernel {

// Local arithmetic for both binary64 and the wide evaluation of thin sources.
// Reconstruct all differences from S01 coordinates in the selected precision.
template <typename Scalar> using Triple = std::array<Scalar, 3>;

template <typename Scalar>
Triple<Scalar> displacement(world::Vector3Double target, world::Vector3Double origin, double inverseLength) {
    return {(Scalar(target.coordinateX) - origin.coordinateX) * inverseLength,
            (Scalar(target.coordinateY) - origin.coordinateY) * inverseLength,
            (Scalar(target.coordinateZ) - origin.coordinateZ) * inverseLength};
}

template <typename Scalar> Scalar dotProduct(const Triple<Scalar>& first, const Triple<Scalar>& second) {
    return first[0] * second[0] + first[1] * second[1] + first[2] * second[2];
}

template <typename Scalar> Triple<Scalar> crossProduct(const Triple<Scalar>& first, const Triple<Scalar>& second) {
    return {first[1] * second[2] - first[2] * second[1], first[2] * second[0] - first[0] * second[2],
            first[0] * second[1] - first[1] * second[0]};
}

template <typename Scalar> Triple<Scalar> scaled(const Triple<Scalar>& vector, const Scalar& factor) {
    return {vector[0] * factor, vector[1] * factor, vector[2] * factor};
}

template <typename Scalar> Scalar length(const Triple<Scalar>& vector) {
    using std::sqrt;
    return sqrt(dotProduct(vector, vector));
}

// A small cross product of long edges can corrupt the face height even
// at an exactly coplanar probe. Reconstruct the two original differences
// before rounding, retaining the precision through cancellation.
inline Triple<double> compensatedArea(world::Vector3Double first, world::Vector3Double second,
                                      world::Vector3Double third, double inverseLength) {
    const auto difference = [&](world::Vector3Double end) {
        const auto [firstValue, firstError] = world::exactSum(end.coordinateX, -first.coordinateX);
        const auto [secondValue, secondError] = world::exactSum(end.coordinateY, -first.coordinateY);
        const auto [thirdValue, thirdError] = world::exactSum(end.coordinateZ, -first.coordinateZ);
        return std::pair{world::Vector3Double{firstValue, secondValue, thirdValue},
                         world::Vector3Double{firstError, secondError, thirdError}};
    };
    const auto [firstEdge, firstError] = difference(second);
    const auto [secondEdge, secondError] = difference(third);
    const auto correction =
        addVectors(computeCrossProduct(firstEdge, secondError), computeCrossProduct(firstError, secondEdge));
    const auto area = addVectors(orientedAreaVector(firstEdge, secondEdge), correction);
    const auto normalized = scaleVector(area, inverseLength * inverseLength);
    return {normalized.coordinateX, normalized.coordinateY, normalized.coordinateZ};
}

// The same oriented edge serves two faces with opposite signs. Integrate first,
// then project onto each normal. See docs/gravity-kernel.md for the line limit.
template <bool conditionThinFaces, typename Scalar>
Triple<Scalar> edgeIntegral(const Triple<Scalar>& edge, const Triple<Scalar>& first, const Triple<Scalar>& second,
                            const Scalar& firstDistance, const Scalar& secondDistance,
                            world::Vector3Double positionMeters, world::Vector3Double start, world::Vector3Double end,
                            double inverseLength) {
    using std::asinh;
    using std::log1p;
    const Scalar extent = length(edge);
    const auto direction = scaled(edge, 1 / extent);
    auto transverse = crossProduct(firstDistance < secondDistance ? first : second, direction);
    const Scalar excess = firstDistance + secondDistance - extent;
    if (excess > extent / 4) {
        return scaled(transverse, log1p(2 * extent / excess));
    }
    if constexpr (conditionThinFaces && std::is_same_v<Scalar, double>) {
        // The small transverse component is amplified by the edge logarithm.
        transverse = scaled(compensatedArea(positionMeters, start, end, inverseLength), 1 / extent);
    }
    const Scalar distance = length(transverse);
    if (distance == 0) {
        return {};
    }
    const Scalar integral =
        asinh(dotProduct(second, direction) / distance) - asinh(dotProduct(first, direction) / distance);
    return scaled(transverse, integral);
}

template <typename Scalar>
Triple<Scalar> conditionedArea(Triple<Scalar> areaVector, world::Vector3Double first, world::Vector3Double second,
                               world::Vector3Double third, double inverseLength) {
    if constexpr (std::is_same_v<Scalar, double>) {
        return compensatedArea(first, second, third, inverseLength);
    } else if (dotProduct(areaVector, areaVector) < 0x1p-52) {
        using Wide = boost::multiprecision::cpp_bin_float_50;
        const auto accurate = crossProduct(displacement<Wide>(second, first, inverseLength),
                                           displacement<Wide>(third, first, inverseLength));
        for (std::size_t axis = 0; axis < 3; ++axis) {
            areaVector[axis] = static_cast<Scalar>(accurate[axis]);
        }
    }
    return areaVector;
}

// The sum 1 + u·v + v·w + w·u equals (u+v)·(u+w) for unit rays.
// Put the most parallel pair last so both sums resolve a nearly opposing ray.
template <bool conditionThinFaces, typename Scalar>
Scalar angleDenominator(const std::array<Triple<Scalar>, 4>& rays, const std::array<Scalar, 4>& distances,
                        const std::array<std::array<Scalar, 4>, 4>& products, std::size_t first, std::size_t second,
                        std::size_t third) {
    using std::abs;
    const Scalar scale = distances[first] * distances[second] * distances[third];
    const Scalar denominator = scale + distances[first] * products[second][third] +
                               distances[second] * products[third][first] + distances[third] * products[first][second];
    if (!conditionThinFaces || abs(denominator) >= scale / 4) {
        return denominator;
    }
    const Scalar oppositeFirst = distances[first] * products[second][third];
    const Scalar oppositeSecond = distances[second] * products[third][first];
    const Scalar oppositeThird = distances[third] * products[first][second];
    if (oppositeSecond > oppositeFirst && oppositeSecond >= oppositeThird) {
        std::swap(first, second);
    } else if (oppositeThird > oppositeFirst) {
        std::swap(first, third);
    }
    const auto common = scaled(rays[first], 1 / distances[first]);
    auto other = scaled(rays[second], 1 / distances[second]);
    auto last = scaled(rays[third], 1 / distances[third]);
    for (std::size_t axis = 0; axis < 3; ++axis) {
        other[axis] += common[axis];
        last[axis] += common[axis];
    }
    return scale * dotProduct(other, last);
}

// In units of the enclosing radius. Orientation is corrected once by the signed
// determinant. The four oriented triangles each contribute to both observables.
template <typename Scalar, bool conditionThinFaces>
GravitySample surfaceIntegral(const world::MaterialVolume& volume, world::Vector3Double positionMeters,
                              double inverseLength, double potentialScale, double accelerationScale) {
    using std::atan2;
    const auto& corners = volume.cornersMeters;
    std::array<Triple<Scalar>, 4> rays;
    std::array<Scalar, 4> distances;
    for (std::size_t index = 0; index < 4; ++index) {
        rays[index] = displacement<Scalar>(corners[index], positionMeters, inverseLength);
        distances[index] = length(rays[index]);
    }
    std::array<std::array<Scalar, 4>, 4> rayProducts;
    std::array<std::array<Triple<Scalar>, 4>, 4> edges;
    for (std::size_t start = 0; start < 4; ++start) {
        for (std::size_t end = start + 1; end < 4; ++end) {
            edges[start][end] = displacement<Scalar>(corners[end], corners[start], inverseLength);
            edges[end][start] = scaled(edges[start][end], Scalar(-1));
            rayProducts[start][end] = rayProducts[end][start] = dotProduct(rays[start], rays[end]);
        }
    }
    const auto integral = [&](std::size_t start, std::size_t end) {
        return edgeIntegral<conditionThinFaces>(edges[start][end], rays[start], rays[end], distances[start],
                                                distances[end], positionMeters, corners[start], corners[end],
                                                inverseLength);
    };
    const auto firstBase = integral(0, 1);
    const auto secondBase = integral(1, 2);
    const auto thirdBase = integral(2, 0);
    const auto firstSide = integral(0, 3);
    const auto secondSide = integral(1, 3);
    const auto thirdSide = integral(2, 3);

    Scalar potential = 0;
    Triple<Scalar> acceleration{};
    const auto face = [&](std::size_t first, std::size_t second, std::size_t third, const Triple<Scalar>& forward,
                          const Triple<Scalar>& ascending, const Triple<Scalar>& descending) {
        auto areaVector = crossProduct(edges[first][second], edges[first][third]);
        if constexpr (conditionThinFaces) {
            areaVector = conditionedArea(areaVector, corners[first], corners[second], corners[third], inverseLength);
        }
        const Scalar twiceArea = length(areaVector);
        const auto normal = scaled(areaVector, 1 / twiceArea);
        const auto closest = distances[first] < distances[second] ? first : second;
        const auto nearest = distances[closest] < distances[third] ? closest : third;
        const Scalar height = dotProduct(normal, rays[nearest]);
        Triple<Scalar> boundary;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            boundary[axis] = forward[axis] + ascending[axis] - descending[axis];
        }
        Scalar surface = dotProduct(normal, boundary);
        if (height != 0) {
            // Van Oosterom & Strackee in unnormalised coordinates. Use the actual
            // face edges for the determinant, even when the rays are nearly parallel.
            const Scalar denominator =
                angleDenominator<conditionThinFaces>(rays, distances, rayProducts, first, second, third);
            surface -= 2 * height * atan2(height * twiceArea, denominator);
        }
        potential += height * surface;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            acceleration[axis] += normal[axis] * surface;
        }
    };
    face(0, 1, 3, firstBase, secondSide, firstSide);
    face(1, 2, 3, secondBase, thirdSide, secondSide);
    face(2, 0, 3, thirdBase, firstSide, thirdSide);
    face(0, 2, 1, scaled(thirdBase, Scalar(-1)), scaled(secondBase, Scalar(-1)), firstBase);
    const Scalar determinant = dotProduct(edges[0][1], crossProduct(edges[0][2], edges[0][3]));
    const Scalar factor = -6 / determinant;
    return {static_cast<double>(factor * potential * potentialScale / 2),
            {static_cast<double>(factor * acceleration[0] * accelerationScale),
             static_cast<double>(factor * acceleration[1] * accelerationScale),
             static_cast<double>(factor * acceleration[2] * accelerationScale)}};
}

} // namespace derivean::simulation::gravity::kernel
