#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/ExactVector.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <initializer_list>
#include <limits>

namespace derivean::world {
namespace {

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
    return contactSign(normal);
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

bool withinContactBand(std::span<const Vector3Double> corners, Vector3Double origin, Vector3Double horizontal,
                       Vector3Double vertical) {
    if (corners.empty()) {
        return false;
    }
    int exponent = commonExponent({origin, horizontal, vertical});
    for (auto corner : corners) {
        exponent = std::min(exponent, commonExponent({corner}));
    }
    const auto sectionNormal =
        exactNormal(relativePosition(horizontal, {}, exponent), relativePosition(vertical, {}, exponent));
    const auto sectionPosition = relativePosition(origin, {}, exponent);
    std::size_t axis = 0;
    for (std::size_t index = 1; index < 3; ++index) {
        if (abs(sectionNormal[index]) > abs(sectionNormal[axis])) {
            axis = index;
        }
    }
    auto lower = relativePosition(corners.front(), {}, exponent);
    auto upper = lower;
    Integer maximumResidual = 0;
    int spacingExponent = exponent;
    const auto sectionOffset = projection(sectionNormal, sectionPosition);
    for (const auto& corner : corners) {
        const auto position = relativePosition(corner, {}, exponent);
        const Integer residual = abs(projection(sectionNormal, position) - sectionOffset);
        maximumResidual = std::max(maximumResidual, residual);
        const std::array coordinates{corner.coordinateX, corner.coordinateY, corner.coordinateZ};
        if (coordinates[axis] != 0) {
            spacingExponent = std::max(spacingExponent, exponentOf(coordinates[axis]));
        }
        for (std::size_t index = 0; index < 3; ++index) {
            lower[index] = std::min(lower[index], position[index]);
            upper[index] = std::max(upper[index], position[index]);
        }
    }
    // One uncertainty scale for the entire planar region. Repeated subdivision
    // must not change its diameter or hide an extreme vertex on another triangle.
    constexpr int shift = std::numeric_limits<double>::digits - 1;
    const auto halfSpacing = powerOfTwo(spacingExponent - exponent + shift - 1);
    Integer allowance = 0;
    for (std::size_t index = 0; index < 3; ++index) {
        const Integer arithmetic = 3 * (upper[index] - lower[index]);
        allowance = std::max(allowance, arithmetic);
    }
    const Integer distance = maximumResidual << shift;
    return distance <= abs(sectionNormal[axis]) * halfSpacing || distance < abs(sectionNormal[axis]) * allowance;
}

namespace {
bool parallelCandidate(const ExactVector& faceNormal, const ExactVector& sectionNormal, std::size_t axis) {
    // Normalize slopes on the dominant axis, including zero slope components.
    const Integer denominator = abs(sectionNormal[axis] * faceNormal[axis]);
    constexpr int slopeShift = std::numeric_limits<double>::digits - 1 - 2;
    for (std::size_t index = 0; index < 3; ++index) {
        const Integer difference = faceNormal[index] * sectionNormal[axis] - sectionNormal[index] * faceNormal[axis];
        if ((abs(difference) << slopeShift) > denominator) {
            return false;
        }
    }
    return true;
}

SectionInequality scaledInequality(const ExactVector& coefficients, const Integer& changePerMeter, int direction) {
    // Keep headroom for summation and edge interpolation even for widely spaced exponents.
    const Integer largest =
        std::max({abs(coefficients[0]), abs(coefficients[1]), abs(coefficients[2]), abs(changePerMeter)});
    if (largest == 0) {
        return {};
    }
    const int shift = std::max(0, static_cast<int>(boost::multiprecision::msb(largest)) - 512);
    const auto scaled = [&](const Integer& coefficient) {
        return direction * scaledInteger(coefficient, shift);
    };
    return {scaled(coefficients[0]), scaled(coefficients[1]), scaled(coefficients[2]), scaled(changePerMeter)};
}
} // namespace

SectionInequality projectedEdge(const std::array<Vector3Double, 3>& face, std::size_t index, Vector3Double origin,
                                Vector3Double horizontal, Vector3Double vertical, Vector3Double movement) {
    const auto first = face[index], second = face[(index + 1) % 3], third = face[(index + 2) % 3];
    const int exponent = commonExponent({first, second, third, origin, horizontal, vertical, movement});
    const auto normal =
        exactNormal(relativePosition(second, first, exponent), relativePosition(movement, {}, exponent));
    const auto value = [&](Vector3Double end, Vector3Double start = {}) {
        return projection(normal, relativePosition(end, start, exponent));
    };
    return scaledInequality({value(origin, first), value(horizontal), value(vertical)}, 0, value(third, first).sign());
}

SectionInequality preciseSectionInequality(const BoundaryPlane& boundary, Vector3Double origin,
                                           Vector3Double horizontal, Vector3Double vertical, Vector3Double movement) {
    const auto& face = boundary.cornersMeters;
    const int exponent = commonExponent({face[0], face[1], face[2], origin, horizontal, vertical, movement});
    const auto faceNormal =
        exactNormal(relativePosition(face[1], face[0], exponent), relativePosition(face[2], face[0], exponent));
    const auto across = relativePosition(horizontal, {}, exponent);
    const auto up = relativePosition(vertical, {}, exponent);
    const auto sectionNormal = exactNormal(across, up);
    const auto facePosition = relativePosition(face[0], {}, exponent);
    const auto sectionPosition = relativePosition(origin, {}, exponent);
    std::size_t axis = 0;
    for (std::size_t index = 1; index < 3; ++index) {
        if (abs(faceNormal[index]) > abs(faceNormal[axis])) {
            axis = index;
        }
    }
    const std::array inward{boundary.inward.coordinateX, boundary.inward.coordinateY, boundary.inward.coordinateZ};
    const int direction = faceNormal[axis].sign() * (inward[axis] > 0 ? 1 : -1);
    // Keep all three coefficients on one scale. Rounding just the offset to zero
    // would move a shallow intersection when the section origin changes.
    auto result = scaledInequality({projection(faceNormal, sectionPosition) - projection(faceNormal, facePosition),
                                    projection(faceNormal, across), projection(faceNormal, up)},
                                   projection(faceNormal, relativePosition(movement, {}, exponent)), direction);
    result.parallelCandidate = sectionNormal[axis] != 0 && parallelCandidate(faceNormal, sectionNormal, axis);
    return result;
}

SectionInequality preciseCartesianInequality(const std::array<Vector3Double, 3>& face, Vector3Double origin,
                                             int interiorOrientation) {
    const Vector3Double across{1, 0, 0};
    const int exponent = commonExponent({face[0], face[1], face[2], origin, across});
    const auto normal =
        exactNormal(relativePosition(face[1], face[0], exponent), relativePosition(face[2], face[0], exponent));
    const auto coefficientScale = relativePosition(across, {}, exponent)[0];
    const auto offset = projection(normal, relativePosition(origin, face[0], exponent));
    return scaledInequality({offset, normal[0] * coefficientScale, normal[1] * coefficientScale},
                            normal[2] * coefficientScale, interiorOrientation);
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
