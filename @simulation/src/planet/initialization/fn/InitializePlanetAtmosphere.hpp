#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Seeds initial per-cell 2-layer dry atmosphere mass, enthalpy, temperature, and initial instantaneous
// top-of-atmosphere outgoing longwave and sensible heat fluxes. Leaves all atmosphere reservoirs zero
// and preserves exact vacuum surface fluxes when enablePlanetaryAtmosphere == false or pressure == 0.
// Replaces initialRadiatedPowerWatts with top-of-atmosphere outgoing longwave power when air is present.
void initializePlanetAtmosphere(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double& initialRadiatedPowerWatts
) noexcept;

} // namespace derivean::simulation::planet
