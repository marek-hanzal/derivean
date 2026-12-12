#include "world-frame/fn/Transform.hpp"
#include <algorithm>

namespace derivean::world {

std::optional<Quaternion> unitRotation(Quaternion rotation) {
    const auto& vector = rotation.vector;
    const auto largest = std::max({std::abs(rotation.scalar), std::abs(vector.coordinateX),
                                   std::abs(vector.coordinateY), std::abs(vector.coordinateZ)});
    if (!(largest > 0. && std::isfinite(largest))) {
        return {};
    }
    rotation.scalar /= largest;
    rotation.vector = {vector.coordinateX / largest, vector.coordinateY / largest, vector.coordinateZ / largest};
    const double squared = rotation.scalar * rotation.scalar + computeVectorLengthSquared(vector);
    if (!std::isfinite(squared)) {
        return {};
    }
    const double inverse = 1. / std::sqrt(squared);
    return Quaternion{rotation.scalar * inverse, scaleVector(vector, inverse)};
}

// Baraff §4, active rotation. Store the images of the three local basis vectors as columns.
MaterialFrame bodyFrame(Vector3Double originMeters, Quaternion unit) {
    MaterialFrame result{originMeters, {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}};
    for (auto& axis : result.axes) {
        const auto twice = scaleVector(computeCrossProduct(unit.vector, axis), 2.);
        axis = addVectors(axis, addVectors(scaleVector(twice, unit.scalar), computeCrossProduct(unit.vector, twice)));
    }
    return result;
}
} // namespace derivean::world
