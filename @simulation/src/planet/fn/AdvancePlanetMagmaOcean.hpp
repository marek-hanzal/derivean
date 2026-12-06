#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "planet/type/PlanetStepMetrics.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Advances the Year-0 global silicate magma ocean using conservative finite-volume
// Local Lax-Friedrichs (Rusanov) shallow-water equations (LeVeque 2002), conservative
// upwind enthalpy advection, and implicit Giordano-Russell-Dingwell (2008) viscous drag
// over orthogonal Spherical Centroidal Voronoi edges (Ringler et al. 2010 MPAS).
// Zero external radiation, atmosphere, solar forcing, or solidification are applied in Slice 0.
PlanetStepMetrics advancePlanetMagmaOcean(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double requestedDeltaSeconds
);

} // namespace derivean::simulation::planet
