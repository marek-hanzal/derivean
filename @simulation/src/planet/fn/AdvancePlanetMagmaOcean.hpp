#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "planet/type/PlanetStepMetrics.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Advances the Year-0 global silicate magma ocean using conservative finite-volume
// Local Lax-Friedrichs (Rusanov) shallow-water equations (LeVeque 2002), conservative
// upwind enthalpy advection, and implicit Giordano-Russell-Dingwell (2008) viscous drag
// over orthogonal Spherical Centroidal Voronoi edges (Ringler et al. 2010 MPAS).
//
// Stability contract: each committed substep computes its own CFL-bounded step size
// dt <= configuration.maximumCourantNumber * minimumCellWidthMeters / maximumWaveSpeed.
// When maximumSubstepBudget > 0 and the budget fills before requestedDeltaSeconds is
// exhausted, the solver stops cleanly without violating CFL and reports the exact
// executedDeltaSeconds and remainingDeltaSeconds so callers can carry or reject the remainder.
PlanetStepMetrics advancePlanetMagmaOcean(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double requestedDeltaSeconds,
    std::uint32_t maximumSubstepBudget = 64U
);

} // namespace derivean::simulation::planet
