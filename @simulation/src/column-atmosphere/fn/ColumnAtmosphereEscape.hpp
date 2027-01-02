#pragma once

#include "column-atmosphere/schema/GlobalColumnSurfaceSummary.hpp"
#include "column-atmosphere/schema/ImpactAtmosphericErosionResult.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAtmosphere {

// Evaluates Ribas et al. (2005) solar extreme-ultraviolet flux [W/m^2] scaled to the planet's present solar constant.
[[nodiscard]] double computeSolarExtremeUltravioletFluxWattsPerSquareMeter(
    double presentSolarConstantWattsPerSquareMeter, double elapsedSeconds) noexcept;

// Evaluates thermal Jeans mass-loss rate [kg/s] from the unit-Knudsen exobase column
// M_exo,i = 4 * pi * R_p^2 * x_i * (mu_i / N_A) / sigma_coll (Catling & Zahnle 2009; Catling & Kasting 2017 Ch. 5).
[[nodiscard]] double computeThermalJeansMassLossRateKilogramsPerSecond(
    double speciesMassKilograms, double speciesMoleFraction, double molarMassKilogramsPerMole,
    double planetRadiusMeters, double surfaceGravityMetersPerSecondSquared, double exobaseTemperatureKelvin) noexcept;

// Applies XUV energy-limited hydrodynamic H2O escape (Watson et al. 1981; Ribas et al. 2005) and gravity-scaled
// thermal Jeans + non-thermal solar-wind ion pickup escape of heavy gases (Catling & Zahnle 2009), returning total
// escaped atmospheric mass [kg] and updating cumulative escaped mass & enthalpy ledgers identically.
double applySecularAtmosphericEscape(planetColumns::PlanetColumns& columns, const GlobalColumnSurfaceSummary& surface,
                                     const time::PhysicalInterval& interval, core::WorkQueue* workQueue = nullptr,
                                     double* postEscapeSpatialWaterMassOut = nullptr,
                                     double* postEscapeSpatialIceMassOut = nullptr);

// Applies Shuvalov (2009, MAPS 44, 1095-1105) 3D oblique SOVA hydrocode atmospheric impact erosion scaling
// capped by the Schlichting, Sari & Yalinewich (2015, Icarus 247) tangent-plane atmospheric cap
// M_cap = M_atm * H / (2 * R_p) and available mechanical escape energy
// (0.5 * m_eroded * v_esc^2 <= availableKineticEnergyJoules), then immediately refreshes derived atmospheric state.
// Hemispherical tangent-plane blowoff is azimuthally symmetric around the local surface normal with mean outward
// direction cosine <cos theta> = 0.5 (strictly satisfying Cauchy-Schwarz |p_atm| <= sqrt(2 * m_atm * E_atm) and zero
// radial torque r x p_atm = 0 about the planetary center).
[[nodiscard]] ImpactAtmosphericErosionResult applyImpactAtmosphericErosionKernel(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin = -1.0, bool deferRadiativeRefresh = false,
    double projectileMassKilograms = 0.0) noexcept;

} // namespace derivean::simulation::columnAtmosphere
