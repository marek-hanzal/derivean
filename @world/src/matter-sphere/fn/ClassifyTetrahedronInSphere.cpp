#include "matter-sphere/fn/ClassifyTetrahedronInSphere.hpp"
#include "material-geometry/fn/ExactVector.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <array>
#include <cstddef>

namespace derivean::world {
namespace {

ExactVector difference(const ExactVector& first, const ExactVector& second) {
    return {first[0] - second[0], first[1] - second[1], first[2] - second[2]};
}

SphereIntersection classifyDistance(const Integer& squaredDistanceNumerator, const Integer& scaledSquaredRadius) {
    if (squaredDistanceNumerator < scaledSquaredRadius) {
        return SphereIntersection::positiveVolume;
    }
    return squaredDistanceNumerator == scaledSquaredRadius ? SphereIntersection::touching
                                                           : SphereIntersection::separate;
}

SphereIntersection classifyEdge(const ExactVector& first, const ExactVector& second, const Integer& squaredRadius) {
    const auto edge = difference(second, first);
    const Integer parameterNumerator = -projection(edge, first);
    const auto squaredLength = projection(edge, edge);
    if (parameterNumerator <= 0 || parameterNumerator >= squaredLength) {
        return SphereIntersection::separate; // The endpoint is checked separately.
    }
    const auto cross = exactNormal(first, edge);
    return classifyDistance(projection(cross, cross), squaredRadius * squaredLength);
}

SphereIntersection classifyFace(const ExactVector& first, const ExactVector& second, const ExactVector& third,
                                const ExactVector& normal, const Integer& planeValue, const Integer& squaredRadius) {
    const auto squaredNormal = projection(normal, normal);
    const auto classification = classifyDistance(planeValue * planeValue, squaredRadius * squaredNormal);
    if (classification == SphereIntersection::separate) {
        return classification;
    }
    // The projected center is parallel to the normal in center-relative coordinates.
    // Its three signed subtriangle areas therefore have the signs of these cross products dotted with the normal.
    if (projection(normal, exactNormal(second, third)) < 0 || projection(normal, exactNormal(third, first)) < 0 ||
        projection(normal, exactNormal(first, second)) < 0) {
        return SphereIntersection::separate;
    }
    return classification;
}

} // namespace

SphereIntersection classifyTetrahedronInSphere(const MaterialVolume& volume, Vector3Double centerMeters,
                                               double radiusMeters) {
    if (containsPosition(volume, centerMeters)) {
        return SphereIntersection::positiveVolume;
    }
    const auto& corners = volume.cornersMeters;
    const Vector3Double radius{radiusMeters, 0, 0};
    const int exponent = commonExponent({centerMeters, radius, corners[0], corners[1], corners[2], corners[3]});
    const auto exactRadius = relativePosition(radius, {}, exponent);
    const Integer squaredRadius = exactRadius[0] * exactRadius[0];
    std::array<ExactVector, 4> offsets;
    auto result = SphereIntersection::separate;
    for (std::size_t corner = 0; corner < offsets.size(); ++corner) {
        auto& offset = offsets[corner];
        offset = relativePosition(corners[corner], centerMeters, exponent);
        result = std::max(result, classifyDistance(projection(offset, offset), squaredRadius));
        if (result == SphereIntersection::positiveVolume) {
            return result;
        }
    }

    bool centerOutside = false;
    for (std::size_t opposite = 0; opposite < offsets.size(); ++opposite) {
        const auto& first = offsets[(opposite + 1) % offsets.size()];
        const auto& second = offsets[(opposite + 2) % offsets.size()];
        const auto& third = offsets[(opposite + 3) % offsets.size()];
        const auto normal = exactNormal(difference(second, first), difference(third, first));
        const auto planeValue = projection(normal, first);
        const auto oppositeValue = projection(normal, difference(offsets[opposite], first));
        // A closest point in the interior of a face to an external center must face that center.
        if (planeValue == 0 || planeValue.sign() != oppositeValue.sign()) {
            continue;
        }
        centerOutside = true;
        result = std::max(result, classifyFace(first, second, third, normal, planeValue, squaredRadius));
        if (result == SphereIntersection::positiveVolume) {
            return result;
        }
    }
    if (!centerOutside) {
        return SphereIntersection::positiveVolume;
    }

    for (std::size_t first = 0; first < offsets.size(); ++first) {
        for (std::size_t second = first + 1; second < offsets.size(); ++second) {
            result = std::max(result, classifyEdge(offsets[first], offsets[second], squaredRadius));
            if (result == SphereIntersection::positiveVolume) {
                return result;
            }
        }
    }
    return result;
}
} // namespace derivean::world
