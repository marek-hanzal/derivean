#pragma once

#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-voxel/schema/MetricCube.hpp"

#include <initializer_list>

namespace derivean::world {

inline Vector3Double cornerOffset(const MetricCube& cube, unsigned corner, double halfEdge) {
    Vector3Double offset{};
    for (unsigned axis = 0; axis < 3; ++axis) {
        const double sign = (corner & (1u << axis)) ? 1. : -1.;
        offset = addVectors(offset, scaleVector(cube.axes[axis], sign * halfEdge));
    }
    return offset;
}

// Opposing curvatures can cancel at every corner of a saddle. In a
// volcanic cell check the six faces and all twelve edge midpoints too.
// Each pair of axes occurs once in cyclic order.
template <typename Check> bool fitsTangentStencil(const MetricCube& cube, double edge, bool volcanic, Check check) {
    const double halfEdge = .5 * edge;
    for (unsigned corner = 0; corner < 8; ++corner) {
        if (!check(cornerOffset(cube, corner, halfEdge))) {
            return false;
        }
    }
    if (!volcanic) {
        return true;
    }
    for (unsigned axis = 0; axis < 3; ++axis) {
        const auto step = scaleVector(cube.axes[(axis + 1) % 3], halfEdge);
        for (const double side : {-halfEdge, halfEdge}) {
            const auto face = scaleVector(cube.axes[axis], side);
            if (!check(face) || !check(addVectors(face, step)) || !check(subtractVectors(face, step))) {
                return false;
            }
        }
    }
    return true;
}

} // namespace derivean::world
