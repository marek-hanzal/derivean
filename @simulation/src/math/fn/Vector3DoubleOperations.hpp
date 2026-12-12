#pragma once

#include "math/schema/Vector3Double.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::math {
using world::addVectors;
using world::computeCrossProduct;
using world::computeDotProduct;
using world::computeVectorLength;
using world::computeVectorLengthSquared;
using world::normalizeVector;
using world::projectOntoTangentPlane;
using world::scaleVector;
using world::subtractVectors;
} // namespace derivean::simulation::math
