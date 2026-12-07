#pragma once

#include "gpu/type/SurfaceCrustReliefParams.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

namespace derivean::engine::gpu {

// Projects global sphere-anchored volcanic crust relief modes (derived solely from planetConfiguration.randomSeed)
// into surfaceAnchor's local ENU frame with FP64-reduced anchor phases (#108).
GpuCrustReliefParams buildSurfaceCrustReliefParams(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const voxel::SurfaceAnchor& surfaceAnchor
) noexcept;

// Evaluates the exact sphere-anchored volcanic crust relief [m] at local (east, north) offsets from the anchor.
// Matches evaluateGlobalCrustRelief in SurfaceContinuumShift.comp.slang identically.
double evaluateSurfaceCrustReliefMeters(
    const GpuCrustReliefParams& params,
    double localEastMeters,
    double localNorthMeters,
    double planetRadiusMeters
) noexcept;

} // namespace derivean::engine::gpu
