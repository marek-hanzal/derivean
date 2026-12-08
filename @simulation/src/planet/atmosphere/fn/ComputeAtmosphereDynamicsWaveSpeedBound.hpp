#pragma once

#include "planet/atmosphere/type/AtmosphereDynamicsWaveSpeedBound.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Derives a provably conservative acoustic + wind wave-speed bound from authoritative per-layer
// hydrostatically referenced pressures, pending outgassing, surface/solar thermal forcing, observed GPU
// peak wave speed, and 1D compressible Riemann rarefaction & stagnation invariants (Toro 2009 Ch. 1 & 4;
// LeVeque 2002; Cantwell 2022) so explicit SCVT dynamics substeps satisfy CFL <= maximumAtmosphereCourantNumber
// from Step 1 across empty-layer fronts, thermal fronts, vacuum outgassing, and baroclinic spin-up (#384).
AtmosphereDynamicsWaveSpeedBound computeAtmosphereDynamicsWaveSpeedBound(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const PlanetDiagnostics& diagnostics,
    double observedGpuPeakWaveSpeedMetersPerSecond = 0.0
) noexcept;

} // namespace derivean::simulation::planet
