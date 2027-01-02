#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnThermal {

// Atmospheric baroclinic eddy horizontal thermal conductance D_atm [W/K] matching LateralClimateEdgeWeights.hpp
// (North 1975; Pierrehumbert 2010; Lebrun et al. 2013; docs/credits.md). Exact 0.0 in vacuum.
[[nodiscard]] double computeAtmosphericBaroclinicDiffusivityWattsPerKelvin(const planetColumns::PlanetColumns& columns,
                                                                           bool atmosphereActive) noexcept;

// Analytical degree-2 spherical harmonic horizontal redistribution efficiency chi in [0, 1) balancing
// horizontal eddy conductance 6*D/R^2 against linearized outgoing longwave conductance 4*eps_eff*sigma*T_s^3
// (North 1975; Pierrehumbert 2010; Lebrun et al. 2013).
[[nodiscard]] double computeDegreeTwoRedistributionEfficiency(
    double horizontalDiffusivityWattsPerKelvin, double planetRadiusMeters,
    double radiativeLinearizedConductanceWattsPerSquareMeterKelvin) noexcept;

// Turbulent liquid magma-ocean horizontal thermal diffusivity D_magma [W/K] from Solomatov (2000) Eq. 12 convective
// velocity and DeRivean Prandtl mixing-length eddy closure gated by normalized Costa et al. (2009) melt mobility
// (strictly 0.0 when crustLiquidFraction <= 0.0).
[[nodiscard]] double computeMagmaOceanHorizontalDiffusivityWattsPerKelvin(
    double crustLiquidFraction, double mantleTemperatureKelvin, double crustThicknessMeters, double mantleDepthMeters,
    double surfaceTemperatureKelvin, double crustTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double planetRadiusMeters, double absorbedSolarFluxWattsPerSquareMeter,
    double radiativeLinearizedConductanceWattsPerSquareMeterKelvin) noexcept;

// Turbulent liquid magma-ocean degree-2 horizontal redistribution efficiency chi_magma in [0, 1) evaluated directly
// from computeMagmaOceanHorizontalDiffusivityWattsPerKelvin and computeDegreeTwoRedistributionEfficiency.
[[nodiscard]] double computeMagmaOceanDegreeTwoRedistributionEfficiency(
    double crustLiquidFraction, double mantleTemperatureKelvin, double crustThicknessMeters, double mantleDepthMeters,
    double surfaceTemperatureKelvin, double crustTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double planetRadiusMeters, double absorbedSolarFluxWattsPerSquareMeter,
    double radiativeLinearizedConductanceWattsPerSquareMeterKelvin) noexcept;

// Evaluates exact zero-sum conservative lateral heat redistribution q_lat,i = chi_i * (S_bar_w - S_i) [W/m^2]
// during magma-ocean and hot-steam-skin substeps where the solid-lid Newton-BiCGSTAB climate solver is skipped.
// Guarantees sum(A_i * q_lat,i) == 0 to machine precision, non-negative S_i + q_lat,i >= 0, exact 0.0 on solid
// airless worlds or uniformInsolationControl, and bitwise 1T == NT parity via deterministic chunk reductions.
void evaluateMagmaOceanLateralHeatFlux(
    const planetColumns::PlanetColumns& columns, bool atmosphereActive, double mantleDepthMeters,
    double solarConstantWattsPerSquareMeter, double greenhouseBlanketingFactor, double atmosphericInfraredOpticalDepth,
    double atmosphericShortwaveAlbedo, double meanBareBondAlbedo, double globalEffectiveBondAlbedo,
    std::span<const double> latitudeFactors, std::span<const double> terrestrialSnowCoverFraction,
    std::vector<double>& absorbedSolarFluxScratch, std::vector<double>& redistributionEfficiencyScratch,
    std::vector<double>& lateralHeatFluxOutput, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnThermal
