#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "planet/type/PlanetStepMetrics.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Material-agnostic conservative finite-volume planetary continuum solver on orthogonal SCVT Voronoi
// edges (Ringler et al. 2010 MPAS). Uses well-balanced hydrostatic reconstruction over arbitrary
// bedrock topography (Audusse et al. 2004), Local Lax-Friedrichs (Rusanov) interface fluxes
// (LeVeque 2002), upwind conservative enthalpy advection, and material-driven constitutive rheology
// (Newtonian water, VFT silicate melts per Giordano et al. 2008, or Coulomb granular flows per
// Savage & Hutter 1989).
//
// Stability contract: each committed substep computes its own CFL-bounded step size
// dt <= configuration.maximumCourantNumber * minimumCellWidthMeters / maximumWaveSpeed.
PlanetStepMetrics advancePlanetContinuum(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double requestedDeltaSeconds,
    std::uint32_t maximumSubstepBudget = 64U
);

// Unconditionally stable deep-time thermal advance (days/years jump) applying exact implicit
// Stefan-Boltzmann radiative cooling to empty space while conserving E_thermal + E_radiated == E_0.
void advancePlanetRadiativeJump(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double jumpDurationSeconds
) noexcept;

} // namespace derivean::simulation::planet
