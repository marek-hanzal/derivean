#pragma once

#include "dual-contouring/schema/DualContouringMesh.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"

namespace derivean::engine::dualContouring {

// Extract a closed outward-wound surface mesh from a sampled Hermite grid using quadric error function minimization
// and crease-preserving normal splitting (Ju et al. 2002; Schaefer and Warren 2004).
[[nodiscard]] DualContouringMesh extractDualContouringMesh(const HermiteSampledGrid& sampledGrid);

} // namespace derivean::engine::dualContouring
