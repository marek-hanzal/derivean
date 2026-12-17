#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Applies conservative area-weighted antisymmetric neighbor-flux smoothing passes to a scalar field on L_surface.
// Exact invariants:
// 1. Exact solid-angle-weighted integral conservation: sum_i Omega_i * f_smooth[i] == sum_i Omega_i * f[i] (< 1e-15).
// 2. Exact constant preservation: f[i] == C everywhere => f_smooth[i] == C everywhere.
// 3. Strict monotonicity & positivity for smoothingStrength in [0, 0.85]: min_nb <= f_smooth[i] <= max_nb.
// 4. Bitwise 1T == NT determinism via double-buffered fixed-chunk parallel sweeps.
void smoothVoronoiScalarFieldConservatively(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            std::vector<double>& valuesInOut, std::uint32_t passCount,
                                            double smoothingStrength = 0.65, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
