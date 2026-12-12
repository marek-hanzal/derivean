#pragma once

#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-voxel/schema/FacePolygon.hpp"
#include "world-voxel/schema/MetricCube.hpp"

#include <stdexcept>

namespace derivean::world::intersection {

inline const Vector3Double& vertexAt(const FacePolygon& face, std::size_t index) {
    return index < face.vertices.size() ? face.vertices[index] : face.overflow.at(index - face.vertices.size());
}

inline FacePolygon rectangle(Vector3Double center, Vector3Double across, Vector3Double up) {
    const auto left = subtractVectors(center, across);
    const auto right = addVectors(center, across);
    return {{{subtractVectors(left, up), subtractVectors(right, up), addVectors(right, up), addVectors(left, up)}}, 4};
}

inline FacePolygon cubeFace(const MetricCube& cube, unsigned axis, double sign) {
    const double half = cube.edgeMeters * 0.5;
    return rectangle(scaleVector(cube.axes[axis], sign * half), scaleVector(cube.axes[(axis + 1) % 3], half),
                     scaleVector(cube.axes[(axis + 2) % 3], half));
}

// Sutherland–Hodgman, one plane per pass. Intersections on a shared edge are computed
// from the positive endpoint in either traversal direction.
inline void clip(FacePolygon& face, const auto& distance) {
    if (!face.count) {
        return;
    }
    FacePolygon result;
    const auto append = [&](Vector3Double point) {
        if (result.count < result.vertices.size()) {
            result.vertices[result.count] = point;
        } else {
            result.overflow.push_back(point);
        }
        ++result.count;
    };
    auto previous = vertexAt(face, face.count - 1);
    double before = distance(previous);
    for (std::size_t index = 0; index < face.count; ++index) {
        const auto current = vertexAt(face, index);
        const double after = distance(current);
        if ((before > 0. && after < 0.) || (before < 0. && after > 0.)) {
            const auto inside = before > 0. ? previous : current;
            const auto outside = before > 0. ? current : previous;
            const double fraction = (before > 0. ? before : after) / std::abs(before - after);
            append(addVectors(inside, scaleVector(subtractVectors(outside, inside), fraction)));
        }
        if (after >= 0.) {
            append(current);
        }
        previous = current;
        before = after;
    }
    face = std::move(result);
}

inline double triangleArea(Vector3Double first, Vector3Double second, Vector3Double third) {
    return 0.5 *
           computeVectorLength(computeCrossProduct(subtractVectors(second, first), subtractVectors(third, first)));
}

inline double integrateFace(const FacePolygon& face, const auto& integral) {
    double sum = 0.;
    for (std::size_t index = 2; index < face.count; ++index) {
        sum += integral(vertexAt(face, 0), vertexAt(face, index - 1), vertexAt(face, index));
    }
    return sum;
}

} // namespace derivean::world::intersection
