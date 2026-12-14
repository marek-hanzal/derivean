#pragma once
#include "material-geometry/fn/ScaledInteger.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <limits>

namespace derivean::world {
using ExactVector = std::array<Integer, 3>;

inline int exponentOf(double coordinate) {
    int exponent = 0;
    std::frexp(coordinate, &exponent);
    return exponent;
}

inline ExactVector relativePosition(Vector3Double point, Vector3Double origin, int minimumExponent) {
    const auto exact = [&](double value) -> Integer {
        if (value == 0) {
            return 0;
        }
        int exponent = 0;
        const double fraction = std::frexp(value, &exponent);
        constexpr int digits = std::numeric_limits<double>::digits;
        const int shift = exponent - minimumExponent;
        if (shift <= std::numeric_limits<std::int64_t>::digits - digits) {
            return static_cast<std::int64_t>(std::ldexp(fraction, digits + shift));
        }
        return powerOfTwo(shift) * static_cast<std::int64_t>(std::ldexp(fraction, digits));
    };
    return {exact(point.coordinateX) - exact(origin.coordinateX), exact(point.coordinateY) - exact(origin.coordinateY),
            exact(point.coordinateZ) - exact(origin.coordinateZ)};
}

// All endpoints are binary64 values. Scaling them by one common power of two preserves
// the sign of the determinant, even for adjacent or subnormal coordinates.
inline int commonExponent(std::initializer_list<Vector3Double> endpoints) {
    int minimumExponent = std::numeric_limits<int>::max();
    for (const auto& point : endpoints) {
        for (const auto coordinate : {point.coordinateX, point.coordinateY, point.coordinateZ}) {
            if (coordinate != 0) {
                minimumExponent = std::min(minimumExponent, exponentOf(coordinate));
            }
        }
    }
    return minimumExponent;
}

inline ExactVector exactNormal(const ExactVector& firstEdge, const ExactVector& secondEdge) {
    return {firstEdge[1] * secondEdge[2] - firstEdge[2] * secondEdge[1],
            firstEdge[2] * secondEdge[0] - firstEdge[0] * secondEdge[2],
            firstEdge[0] * secondEdge[1] - firstEdge[1] * secondEdge[0]};
}

inline Integer projection(const ExactVector& normal, const ExactVector& offset) {
    return normal[0] * offset[0] + normal[1] * offset[1] + normal[2] * offset[2];
}

// S01 owns exact contacts by an infinitesimal step toward +X, then +Y, then +Z.
inline int contactSign(const ExactVector& normal) {
    for (const auto& component : normal) {
        if (component != 0) {
            return component.sign();
        }
    }
    return 0;
}
} // namespace derivean::world
