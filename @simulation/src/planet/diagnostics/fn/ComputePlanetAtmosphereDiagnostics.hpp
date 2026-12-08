#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Reduces per-cell atmospheric mass, thermal energy, temperature, outgassing, and combined
// vacuum + active-atmosphere TOA radiative/solar ledgers from PlanetState into PlanetDiagnostics.
void populatePlanetAtmosphereDiagnostics(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    double surfaceVolumetricHeatCapacityJoulesPerCubicMeterKelvin,
    PlanetDiagnostics& diagnostics
) noexcept;

} // namespace derivean::simulation::planet
