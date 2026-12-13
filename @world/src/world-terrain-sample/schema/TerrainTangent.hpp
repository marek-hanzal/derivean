#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

// Linearization at the centre of one probe subdivision. Gradients are in
// planet axes. The offset is measured from the original probe centre.
struct TerrainTangent {
    Vector3Double centerOffsetMeters;
    Vector3Double direction;
    double referenceRadiusMeters;
    double radiusMeters;
    double reachMeters;
    double equivalentRiseMeters;
    Vector3Double scaledRiseGradient;
};

} // namespace derivean::world
