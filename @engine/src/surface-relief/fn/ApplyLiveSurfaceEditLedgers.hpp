#pragma once

#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Applies active live impact-crater and brittle-fracture ledger edits onto one evaluated surface sample.
// Preserves overlying liquid water (and regional floating-ice concentration for Pass-1 chunk cohesion) whenever the
// edited solid surface stays below the liquid water elevation, retains floating consolidated surface ice when edited
// above waterline over an underlying water column, and clears water state only when solid bedrock emerges above water.
[[nodiscard]] bool applyLiveSurfaceEditLedgersToSample(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                                       bool includeDepositedBolideVoxels,
                                                       SurfaceMaterialSample& sampleInOut, double& elevationMetersInOut,
                                                       bool includeLiveSeismicEdits = true) noexcept;

} // namespace derivean::engine::surfaceExplorer
