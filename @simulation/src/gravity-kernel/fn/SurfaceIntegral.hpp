#pragma once

#include "gravity/schema/GravitySample.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include <array>
#include <cmath>
#include <cstddef>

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

// The same oriented edge serves two faces with opposite signs. Integrate first,
// then project onto each normal. See docs/gravity-kernel.md for the line limit.
template <typename Scalar>
Triple<Scalar> edgeIntegral(const Triple<Scalar>& edge, const Triple<Scalar>& first, const Triple<Scalar>& second,
                            const Scalar& firstDistance, const Scalar& secondDistance) {
    using std::asinh;
    using std::log1p;
    const Scalar extent = length(edge);
    const auto direction = scaled(edge, 1 / extent);
    const auto transverse = crossProduct(firstDistance < secondDistance ? first : second, direction);
    const Scalar excess = firstDistance + secondDistance - extent;
    if (excess > extent / 4) {
        return scaled(transverse, log1p(2 * extent / excess));
    }
    const Scalar distance = length(transverse);
    if (distance == 0) {
        return {};
    }
    const Scalar integral =
        asinh(dotProduct(second, direction) / distance) - asinh(dotProduct(first, direction) / distance);
    return scaled(transverse, integral);
}

// In units of the enclosing radius. Orientation is corrected once by the signed
// determinant. The four oriented triangles each contribute to both observables.
template <typename Scalar>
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
        return edgeIntegral(edges[start][end], rays[start], rays[end], distances[start], distances[end]);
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
        const auto areaVector = crossProduct(edges[first][second], edges[first][third]);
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
            const Scalar denominator = distances[first] * distances[second] * distances[third] +
                                       distances[first] * rayProducts[second][third] +
                                       distances[second] * rayProducts[third][first] +
                                       distances[third] * rayProducts[first][second];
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
