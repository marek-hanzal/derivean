#pragma once

#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] bool hasAnyActiveSurfaceReliefOverlay(const SurfaceRelief& relief) noexcept;

// Applies local surface-flow, magma-ocean crust parity, live bolide crater, and live seismic overlays in canonical
// order onto one evaluated planetary stage sample.
void compositeSurfaceReliefOverlays(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                    bool usePhotometricAreaAverage, bool includeDepositedBolideVoxels,
                                    SurfaceMaterialSample& sampleInOut, double& elevationMetersInOut) noexcept;

} // namespace derivean::engine::surfaceExplorer
