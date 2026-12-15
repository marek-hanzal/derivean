#pragma once

#include "math/schema/Vector3Double.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::math {
using core::addVectors;
using core::computeCrossProduct;
using core::computeDotProduct;
using core::computeVectorLength;
using core::computeVectorLengthSquared;
using core::normalizeVector;
using core::projectOntoTangentPlane;
using core::scaleVector;
using core::subtractVectors;
} // namespace derivean::simulation::math
