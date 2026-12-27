#pragma once

#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Applies active live impact-crater and brittle-fracture ledger edits onto one evaluated surface sample.
// Preserves overlying liquid water (and clears shattered floating surface ice) whenever the edited solid surface stays
// below the liquid water elevation, and clears water state only when uplift or deposition emerges at or above water.
[[nodiscard]] bool applyLiveSurfaceEditLedgersToSample(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                                       bool includeDepositedBolideVoxels,
                                                       SurfaceMaterialSample& sampleInOut,
                                                       double& elevationMetersInOut) noexcept;

} // namespace derivean::engine::surfaceExplorer
