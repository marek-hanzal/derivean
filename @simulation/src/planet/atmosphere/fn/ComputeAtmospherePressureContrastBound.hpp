#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Exact 1D compressible Riemann rarefaction escape velocity upper bound (Toro 2009 Ch. 4 §§4.3, 4.6;
// LeVeque 2002; Cantwell 2022):
//   u_max = (2 / (gamma - 1)) * c_max * (1 - (p_min / p_max)^((gamma - 1) / (2 * gamma))).
double computeAtmosphereRiemannRarefactionVelocityBound(
    double minimumReferencedPressure,
    double maximumReferencedPressure,
    double acousticSpeedMetersPerSecond,
    double adiabaticIndexGamma
) noexcept;

// Evaluates per-layer (total column, lower layer, and interface-referenced upper layer) hydrostatic
// pressure-thickness contrasts across the SCVT sphere and returns the maximum compressible Riemann
// rarefaction velocity bound [m/s] (vanishing identically for isothermal mountain rest states).
double computeAtmospherePerLayerRiemannExpansionBound(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    double lowerScaleTemperatureKelvin,
    double upperScaleTemperatureKelvin,
    double referenceAcousticSpeedMetersPerSecond,
    double lowerPeakAcousticSpeedMetersPerSecond,
    double upperPeakAcousticSpeedMetersPerSecond,
    bool& hasAnyAtmosphericMassOut
) noexcept;

} // namespace derivean::simulation::planet
