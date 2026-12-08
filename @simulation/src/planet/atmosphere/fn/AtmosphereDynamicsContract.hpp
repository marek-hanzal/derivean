#pragma once

#include "planet/atmosphere/type/AtmosphereDynamicsSubstepSchedule.hpp"
#include "planet/type/PlanetAtmosphereConfiguration.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Ideal dry-gas adiabatic index gamma = c_p / c_v = 1 / (1 - kappa).
double computeAtmosphereAdiabaticIndexGamma(
    const PlanetAtmosphereConfiguration& configuration
) noexcept;

// Adiabatic acoustic / Lamb external wave speed c_s = sqrt(gamma * R_d * T) [m/s] (Vallis 2017 Ch. 3).
double computeAtmosphereAcousticWaveSpeedMetersPerSecond(
    const PlanetAtmosphereConfiguration& configuration,
    double temperatureKelvin
) noexcept;

// Computes the deterministic CFL-safe substep schedule for a requested dynamics interval on SCVT (#384).
// Live 60 Hz / 1 s steps execute in 1 substep; longer sub-daily intervals subdivide deterministically.
// Never stretches substepDeltaSeconds above maximumSafeSubstepSeconds when the per-dispatch substep
// budget is exhausted; remainingDurationSeconds carries any unscheduled remainder explicitly.
AtmosphereDynamicsSubstepSchedule computeAtmosphereDynamicsSubstepSchedule(
    const PlanetConfiguration& configuration,
    double minimumCellWidthMeters,
    double requestedStepDeltaSeconds,
    double referenceTemperatureKelvin,
    double requiredWindSpeedAllowanceMetersPerSecond = 0.0
) noexcept;

// Shared layer kinetic energy per unit area K = |P|^2 / (2 * m) [J/m^2] (0 when m <= 0).
double computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
    double columnMassKilogramsPerSquareMeter,
    double momentumComponentX,
    double momentumComponentY,
    double momentumComponentZ
) noexcept;

// Pure initial-state seeder for an isothermal resting hydrostatic 2-layer atmosphere over arbitrary
// surface topography z_s = bedrockElevation + fluidDepth (Audusse et al. 2004; Vallis 2017 Ch. 3).
// Evaluates hydrostatic balance from the GPU-represented float32 surface elevation so discrete
// resting mountain columns start in exact equilibrium with PlanetAtmosphereEdgeFlux.
void initializeHydrostaticAtmosphereOverOrography(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    double uniformTemperatureKelvin,
    PlanetState& state
) noexcept;

} // namespace derivean::simulation::planet
