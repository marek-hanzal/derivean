#pragma once

#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"
#include "sphere/type/StormCell.hpp"

namespace derivean::sim {

// Seeds initial active global hurricanes, extratropical comma cyclones, and severe continental supercells
// directly from the planet's live ocean temperature, land mask, and baroclinic storm tracks.
void initStormSystems(SpectralAir& air, const SpherePlanet& planet);

// Advances every storm cell on S²: T42 steering + Coriolis beta-drift, WISHE warm-ocean intensification /
// landfall decay, baroclinic occlusion, diurnal supercell growth, retirement, and organic new storm genesis.
void stepStormSystems(SpectralAir& air, const SpherePlanet& planet, double dt);

// Evaluates exact analytic Holland hurricane vortex + spiral rainbands + pinhole eye, extratropical comma head
// + cold front + dry slot, and supercell mesocyclone + downwind anvil at any unit ECEF direction `u`.
StormContribution sampleStormSystems(const SpectralAir& air, Vec3 u);

} // namespace derivean::sim
