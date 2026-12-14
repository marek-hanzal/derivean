#pragma once
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-section/fn/RoundFaceRoot.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::world {
[[nodiscard]] inline ExactPosition exactPlanePosition(Vector3Double position) {
    return {rationalCoordinate(position.coordinateX), rationalCoordinate(position.coordinateY),
            rationalCoordinate(position.coordinateZ)};
}

[[nodiscard]] inline Vector3Double roundExactPosition(const ExactPosition& position) {
    return {roundRationalToBinary64(position[0]), roundRationalToBinary64(position[1]),
            roundRationalToBinary64(position[2])};
}

[[nodiscard]] inline ExactPosition faceDifference(const ExactPosition& first, const ExactPosition& second) {
    return {first[0] - second[0], first[1] - second[1], first[2] - second[2]};
}

[[nodiscard]] inline ExactPosition faceCrossProduct(const ExactPosition& first, const ExactPosition& second) {
    return {first[1] * second[2] - first[2] * second[1], first[2] * second[0] - first[0] * second[2],
            first[0] * second[1] - first[1] * second[0]};
}

[[nodiscard]] inline boost::multiprecision::cpp_rational faceDotProduct(const ExactPosition& first,
                                                                        const ExactPosition& second) {
    return first[0] * second[0] + first[1] * second[1] + first[2] * second[2];
}

[[nodiscard]] inline Vector3Double unitFaceNormal(const ExactPosition& normal) {
    const boost::multiprecision::cpp_rational squaredLength = faceDotProduct(normal, normal);
    const auto component = [&](const boost::multiprecision::cpp_rational& value) {
        return value.sign() * roundFaceRoot(value * value / squaredLength);
    };
    return {component(normal[0]), component(normal[1]), component(normal[2])};
}

} // namespace derivean::world
