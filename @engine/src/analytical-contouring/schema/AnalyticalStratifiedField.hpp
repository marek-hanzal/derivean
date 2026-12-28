#pragma once

#include "analytical-contouring/schema/AnalyticalConvexSolid.hpp"

#include <vector>

namespace derivean::engine::analyticalContouring {

// Piecewise-planar stratified volume represented as the union of convex solid blocks minus optional convex void
// cavities (undercuts, crevices, and multi-span open-air arches) with exact analytical boundary planes.
struct AnalyticalStratifiedField {
    std::vector<AnalyticalConvexSolid> solidBlocks;
    std::vector<AnalyticalConvexSolid> voidCavities;
};

} // namespace derivean::engine::analyticalContouring
