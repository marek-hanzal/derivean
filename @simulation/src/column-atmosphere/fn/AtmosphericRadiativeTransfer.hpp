#pragma once

#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/schema/AtmosphericRadiativeProperties.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

namespace derivean::simulation::columnAtmosphere {

// Evaluates C-infinity semi-gray convective-radiative greenhouse blanketing, physical molecular-Rayleigh + condensing
// cloud Bond albedo, and North (1975) meridional heat transport strictly from authoritative species masses/pressures,
// Dalton mole fractions, gravity, and surface temperature.
// Exact vacuum limit: surfacePressurePascals <= 0 -> tau = 0, greenhouseFactor = 1, albedo = bareSurfaceBondAlbedo.
[[nodiscard]] AtmosphericRadiativeProperties evaluateAtmosphericRadiativeProperties(
    const PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
    double meanSurfaceTemperatureKelvin, double bareSurfaceBondAlbedo,
    double spatialSurfaceWaterMassKilograms = 0.0) noexcept;

// Recomputes pure hydrostatic surface pressure, exact Dalton mole-fraction partial pressures (p_i = x_i * P_total),
// mean molar mass, and scale height from authoritative gas masses (zero radiative/transcendental work).
void refreshHydrostaticAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                       double surfaceAreaSquareMeters, double meanSurfaceTemperatureKelvin) noexcept;

// Recomputes derived radiative and condensate properties from already-synchronized hydrostatic state.
void refreshRadiativeAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                     double meanSurfaceTemperatureKelvin, double bareSurfaceBondAlbedo = 0.09,
                                     double spatialSurfaceWaterMassKilograms = 0.0) noexcept;

// Recomputes all derived hydrostatic pressures using exact Dalton mole fractions (p_i = x_i * P_total), molar mass,
// scale height, and radiative properties from authoritative gas masses.
void refreshDerivedAtmosphereState(PlanetAtmosphereState& state, double surfaceGravityMetersPerSecondSquared,
                                   double surfaceAreaSquareMeters, double meanSurfaceTemperatureKelvin,
                                   double bareSurfaceBondAlbedo = 0.09,
                                   double spatialSurfaceWaterMassKilograms = 0.0) noexcept;

} // namespace derivean::simulation::columnAtmosphere
