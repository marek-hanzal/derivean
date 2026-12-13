#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <boost/multiprecision/cpp_int.hpp>
#include <initializer_list>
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

// All endpoints are binary64 values. Scaling them by one common power of two preserves
// the sign of the determinant, even for adjacent or subnormal coordinates.
int commonExponent(std::initializer_list<Vector3Double> endpoints) {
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

ExactVector exactNormal(const ExactVector& firstEdge, const ExactVector& secondEdge) {
    return {firstEdge[1] * secondEdge[2] - firstEdge[2] * secondEdge[1],
            firstEdge[2] * secondEdge[0] - firstEdge[0] * secondEdge[2],
            firstEdge[0] * secondEdge[1] - firstEdge[1] * secondEdge[0]};
}

Integer projection(const ExactVector& normal, const ExactVector& offset) {
    return normal[0] * offset[0] + normal[1] * offset[1] + normal[2] * offset[2];
}

int exactSign(const DirectedSegment& first, const DirectedSegment& second, const DirectedSegment& displacement,
              bool assignContact) {
    const int minimumExponent =
        commonExponent({first[0], first[1], second[0], second[1], displacement[0], displacement[1]});
    const auto firstEdge = relativePosition(first[1], first[0], minimumExponent);
    const auto secondEdge = relativePosition(second[1], second[0], minimumExponent);
    const auto offset = relativePosition(displacement[1], displacement[0], minimumExponent);
    const auto normal = exactNormal(firstEdge, secondEdge);
    const auto determinant = projection(normal, offset);
    if (determinant != 0 || !assignContact) {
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

int filteredSign(const DirectedSegment& first, const DirectedSegment& second, const DirectedSegment& displacement,
                 bool assignContact) {
    const auto firstEdge = subtractVectors(first[1], first[0]);
    const auto secondEdge = subtractVectors(second[1], second[0]);
    const auto offset = subtractVectors(displacement[1], displacement[0]);
    const auto value = computeDotProduct(computeCrossProduct(firstEdge, secondEdge), offset);
    // Filter only unambiguous signs. The six triple products are each bounded by the
    // product of the three maximum components. See docs/matter.md and credits.md.
    const double product = largestComponent(firstEdge) * largestComponent(secondEdge);
    const double scale = product * largestComponent(offset);
    if (std::isnormal(product) && std::isnormal(scale) &&
        std::abs(value) > 64 * std::numeric_limits<double>::epsilon() * scale) {
        return value > 0 ? 1 : -1;
    }
    return exactSign(first, second, displacement, assignContact);
}

int side(Vector3Double origin, Vector3Double second, Vector3Double third, Vector3Double position) {
    return filteredSign({origin, second}, {origin, third}, {origin, position}, true);
}
} // namespace

int orientationSign(const DirectedSegment& first, const DirectedSegment& second, const DirectedSegment& displacement) {
    if (displacement[0] == displacement[1]) {
        return 0;
    }
    return filteredSign(first, second, displacement, false);
}

int parallelPlaneSeparation(const std::array<Vector3Double, 3>& face, Vector3Double origin, Vector3Double horizontal,
                            Vector3Double vertical) {
    // All coordinates use one integer scale. For a common normal axis, the intercept is
    // dot(normal, origin) / normal[axis]. Cross multiply to avoid rounding either slope.
    const int exponent = commonExponent({face[0], face[1], face[2], origin, horizontal, vertical});
    const auto faceNormal =
        exactNormal(relativePosition(face[1], face[0], exponent), relativePosition(face[2], face[0], exponent));
    const auto sectionNormal =
        exactNormal(relativePosition(horizontal, {}, exponent), relativePosition(vertical, {}, exponent));
    std::size_t axis = 0;
    for (std::size_t index = 1; index < 3; ++index) {
        if (abs(sectionNormal[index]) > abs(sectionNormal[axis])) {
            axis = index;
        }
    }
    const Integer sectionValue = projection(sectionNormal, relativePosition(origin, {}, exponent)) * faceNormal[axis];
    const Integer faceValue = projection(faceNormal, relativePosition(face[0], {}, exponent)) * sectionNormal[axis];
    const Integer difference = sectionValue - faceValue;
    // 16 binary64 epsilons. This band belongs to the plane equations, not the
    // sizes of the incident triangles or the parameter origin of an individual tile.
    constexpr int shift = std::numeric_limits<double>::digits - 1 - 4;
    if ((abs(difference) << shift) <= std::max(abs(sectionValue), abs(faceValue))) {
        return 0;
    }
    return difference.sign() * faceNormal[axis].sign();
}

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
