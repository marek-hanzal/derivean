#pragma once

#include "fault-history/schema/FaultMarker.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::planet {

// Rotate the position and both wall axes together. The half-angle form
// avoids subtracting two nearly equal cosines for centimetric motion.
inline void advectFault(FaultMarker& marker, world::Vector3Double rotationRadians) {
    using namespace world;
    const auto angle = computeVectorLength(rotationRadians);
    if (angle == 0.) {
        return;
    }
    const auto axis = scaleVector(rotationRadians, 1. / angle);
    const auto halfSine = std::sin(angle / 2.);
    const auto sine = std::sin(angle);
    const auto rotate = [&](Vector3Double initial) {
        const auto first = computeCrossProduct(axis, initial);
        const auto second = computeCrossProduct(axis, first);
        return addVectors(initial, addVectors(scaleVector(first, sine), scaleVector(second, 2. * halfSine * halfSine)));
    };
    marker.direction = normalizeVector(rotate(marker.direction));
    marker.normal = normalizeVector(projectOntoTangentPlane(rotate(marker.normal), marker.direction));
}

} // namespace derivean::simulation::planet
