#pragma once

#include "plate-balance/schema/PlateBalanceWorkspace.hpp"
#include "plate-balance/schema/PlateResistance.hpp"

#include <span>

namespace derivean::simulation::planet {

struct SurfaceStrainGeometry;

// One resistance per prepared surface stencil. All other spans follow MantleEdge order, first to second.
// Positive drag in W/(kg/s)². Keep the output separate from the inputs and consume only on success.
// The correction adds to the request before joint admission of material transfers.
// With S = sum Bᵀ K B and D = diag(drag), solve (D + S) correction = -S request.
// Require the recomputed residual in the inverse drag norm to be at most 1e-8 times
// the correction in the drag norm. Apply the same relative tolerance to D⁻¹ residual
// versus correction in kg/s (Euclidean norm). Return false on invalid inputs or unresolved balance.
[[nodiscard]] bool solvePlateBalance(const SurfaceStrainGeometry& geometry, std::span<const PlateResistance> resistance,
                                     std::span<const double> drag, std::span<const double> requestedKilogramsPerSecond,
                                     std::span<double> correctionKilogramsPerSecond, PlateBalanceWorkspace& workspace);

} // namespace derivean::simulation::planet
