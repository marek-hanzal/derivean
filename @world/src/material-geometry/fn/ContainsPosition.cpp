#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <boost/multiprecision/cpp_int.hpp>
#include <limits>

namespace derivean::world {
namespace {

using Integer = boost::multiprecision::cpp_int;
using ExactVector = std::array<Integer, 3>;

int exponentOf(double coordinate) {
    int exponent = 0;
    std::frexp(coordinate, &exponent);
    return exponent;
}

ExactVector relativePosition(Vector3Double point, Vector3Double origin, int minimumExponent) {
    const auto exact = [&](double value) -> Integer {
        if (value == 0) {
            return 0;
        }
        int exponent = 0;
        const double fraction = std::frexp(value, &exponent);
        const auto significand = static_cast<std::int64_t>(std::ldexp(fraction, std::numeric_limits<double>::digits));
        return Integer(significand) << (exponent - minimumExponent);
    };
    return {exact(point.coordinateX) - exact(origin.coordinateX), exact(point.coordinateY) - exact(origin.coordinateY),
            exact(point.coordinateZ) - exact(origin.coordinateZ)};
}

// All four points are binary64 values. Scaling them by one common power of two preserves
// the sign of the determinant, even for adjacent or subnormal coordinates.
int exactSide(Vector3Double origin, Vector3Double second, Vector3Double third, Vector3Double position) {
    int minimumExponent = std::numeric_limits<int>::max();
    for (const auto& point : {origin, second, third, position}) {
        for (const auto coordinate : {point.coordinateX, point.coordinateY, point.coordinateZ}) {
            if (coordinate != 0) {
                minimumExponent = std::min(minimumExponent, exponentOf(coordinate));
            }
        }
    }
    const auto firstEdge = relativePosition(second, origin, minimumExponent);
    const auto secondEdge = relativePosition(third, origin, minimumExponent);
    const auto offset = relativePosition(position, origin, minimumExponent);
    const ExactVector normal{firstEdge[1] * secondEdge[2] - firstEdge[2] * secondEdge[1],
                             firstEdge[2] * secondEdge[0] - firstEdge[0] * secondEdge[2],
                             firstEdge[0] * secondEdge[1] - firstEdge[1] * secondEdge[0]};
    const Integer determinant = normal[0] * offset[0] + normal[1] * offset[1] + normal[2] * offset[2];
    if (determinant != 0) {
        return determinant.sign();
    }
    // Exact contact is owned by an infinitesimal step toward +X, then +Y, then +Z.
    for (const auto& component : normal) {
        if (component != 0) {
            return component.sign();
        }
    }
    return 0;
}

double largestComponent(Vector3Double vector) {
    return std::max({std::abs(vector.coordinateX), std::abs(vector.coordinateY), std::abs(vector.coordinateZ)});
}

int side(Vector3Double origin, Vector3Double second, Vector3Double third, Vector3Double position) {
    const auto firstEdge = subtractVectors(second, origin);
    const auto secondEdge = subtractVectors(third, origin);
    const auto offset = subtractVectors(position, origin);
    const auto value = computeDotProduct(computeCrossProduct(firstEdge, secondEdge), offset);
    // Filter only unambiguous signs. The six triple products are each bounded by the
    // product of the three maximum components. See docs/matter.md and credits.md.
    const double scale = largestComponent(firstEdge) * largestComponent(secondEdge) * largestComponent(offset);
    if (std::isnormal(scale) && std::abs(value) > 64 * std::numeric_limits<double>::epsilon() * scale) {
        return value > 0 ? 1 : -1;
    }
    return exactSide(origin, second, third, position);
}
} // namespace

bool containsPosition(const MaterialVolume& volume, Vector3Double position) {
    const auto& corners = volume.cornersMeters;
    const auto orientation = side(corners[0], corners[1], corners[2], corners[3]);
    // Cyclically permuting four vertices reverses orientation at each step.
    for (std::size_t start = 0; start < 4; ++start) {
        if (side(corners[start], corners[(start + 1) % 4], corners[(start + 2) % 4], position) !=
            (start % 2 == 0 ? orientation : -orientation)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world
