#include "material-geometry/fn/VolumeGeometry.hpp"

#include <algorithm>
#include <limits>

namespace derivean::world {
namespace {

// Project relative to a nearby corner. Treat roundoff in coplanar dot products as contact.
bool separated(const MaterialVolume& first, const MaterialVolume& second, Vector3Double axis, Vector3Double origin) {
    if (axis == Vector3Double{}) {
        return false;
    }
    double magnitude = 0;
    const auto interval = [&](const MaterialVolume& volume) {
        double lower = std::numeric_limits<double>::infinity();
        double upper = -lower;
        for (const auto& corner : volume.cornersMeters) {
            const auto displacement = subtractVectors(corner, origin);
            const double coordinate = computeDotProduct(axis, displacement);
            magnitude = std::max(magnitude, std::abs(axis.coordinateX * displacement.coordinateX) +
                                                std::abs(axis.coordinateY * displacement.coordinateY) +
                                                std::abs(axis.coordinateZ * displacement.coordinateZ));
            lower = std::min(lower, coordinate);
            upper = std::max(upper, coordinate);
        }
        return std::pair{lower, upper};
    };
    const auto [firstLower, firstUpper] = interval(first);
    const auto [secondLower, secondUpper] = interval(second);
    const double tolerance = 16 * std::numeric_limits<double>::epsilon() * magnitude;
    return firstUpper - secondLower <= tolerance || secondUpper - firstLower <= tolerance;
}

std::array<Vector3Double, 6> edgeDirections(const MaterialVolume& volume) {
    std::array<Vector3Double, 6> directions;
    std::size_t next = 0;
    for (std::size_t start = 0; start < 3; ++start) {
        for (std::size_t end = start + 1; end < 4; ++end) {
            directions[next++] = subtractVectors(volume.cornersMeters[end], volume.cornersMeters[start]);
        }
    }
    return directions;
}

} // namespace

bool interiorsIntersect(const MaterialVolume& first, const MaterialVolume& second) {
    // Convex polyhedra separate on a face normal or the common normal of two edges (credits.md).
    for (const auto* volume : {&first, &second}) {
        for (const auto& plane : volumePlanes(*volume)) {
            if (separated(first, second, plane.inward, plane.origin)) {
                return false;
            }
        }
    }
    const auto secondEdges = edgeDirections(second);
    for (const auto& firstEdge : edgeDirections(first)) {
        for (const auto& secondEdge : secondEdges) {
            if (separated(first, second, computeCrossProduct(firstEdge, secondEdge), first.cornersMeters.front())) {
                return false;
            }
        }
    }
    return true;
}
} // namespace derivean::world
