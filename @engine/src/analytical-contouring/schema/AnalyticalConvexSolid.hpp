#pragma once

#include "analytical-contouring/schema/AnalyticalHalfSpacePlane.hpp"

#include <vector>

namespace derivean::engine::analyticalContouring {

// Convex solid volume defined as the intersection of its oriented analytical boundary half-spaces.
struct AnalyticalConvexSolid {
    std::vector<AnalyticalHalfSpacePlane> boundaryPlanes;
};

} // namespace derivean::engine::analyticalContouring
