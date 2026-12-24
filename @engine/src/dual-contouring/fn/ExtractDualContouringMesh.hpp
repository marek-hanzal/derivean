#pragma once

#include "dual-contouring/schema/DualContouringMesh.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"

namespace derivean::engine::dualContouring {

// Extract a closed outward-wound surface mesh from a sampled Hermite grid using quadric error function minimization,
// manifold cell-component and saddle resolution, and crease-preserving normal splitting (Ju et al. 2002; Schaefer and
// Warren 2002, TR02-408; Schaefer, Ju, and Warren 2007).
[[nodiscard]] DualContouringMesh extractDualContouringMesh(const HermiteSampledGrid& sampledGrid);

} // namespace derivean::engine::dualContouring
