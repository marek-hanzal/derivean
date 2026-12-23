#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <cstdint>
#include <limits>

namespace derivean::simulation::columnHydrosphere {

// Global mean oceanic evaporation flux at 288.15 K (~1.15 m/yr; Trenberth et al. 2007; Held & Soden 2006).
inline constexpr double referenceEarthEvaporationMetersPerSecond = 1.15 / chronology::secondsPerJulianYear;
inline constexpr double referenceEvaporationTemperatureKelvin = 288.15;

// Characteristic horizontal atmospheric moisture transport length L_moist ~ 2,500 km (~9-day vapor residence time at
// ~3-4 m/s net meridional/zonal eddy dispersion; Trenberth 1998; Held & Soden 2006).
inline constexpr double atmosphericMoistureTransportLengthMeters = 2.5e6;

// Bounded Clausius-Clapeyron evaporation enhancement factor for extreme hot greenhouse atmospheres, plus smooth
// frozen-surface sublimation attenuation below 273.15 K (~8% of open liquid evaporation rate).
inline constexpr double maximumEvaporationSaturationMultiplier = 80.0;
inline constexpr double sublimationPhaseTransitionLowerKelvin = 263.15;
inline constexpr double sublimationPhaseTransitionUpperKelvin = 273.15;
inline constexpr double frozenSublimationRateRatio = 0.08;

// Strict nucleate-boiling superheat margin above T_boil(P) [K] so exact Clausius-Clapeyron coexistence
// (e_sat(T) == P_total) never triggers false boiling, plus meridional warm-belt ratio for 1D vapor-dominated worlds
// (derived from annualMeanLatitudeInsolationFactor(0)^(1/4) ~ 1.051 with modest albedo/greenhouse contrast).
inline constexpr double localBoilingSuperheatMarginKelvin = 1.0;
inline constexpr double vaporDominatedMeridionalWarmRatio = 1.08;

// Single-step depth-dependent turnover cap f_cap(d) = 0.25 + 0.75 * exp(-d / 300 m): >90% single-step evaporative
// drawdown for shallow ponds (<= 40 m), ~63.5% at 200 m, asymptoting to 25% for deep oceans to preserve multi-Myr
// disconnected sea memory without single-step whole-ocean relocation.
inline constexpr double minimumDeepOceanTurnoverCapFraction = 0.25;
inline constexpr double deepOceanTurnoverScaleDepthMeters = 300.0;

// Dimensionless Budyko (1974) aridity cutoff weight in P_net = max(0, P_gross - w * E_pot_scaled): suppresses net
// rainfall where scaled evaporative demand dominates gross moisture convergence (subtropical belts and rain shadows)
// while conserving 100% of precipitable water mass into humid surplus catchments.
inline constexpr double budykoAridityEvaporativeDemandWeight = 0.85;

// Characteristic topographic slope scale for windward orographic uplift and leeward rain shadow (Roe 2005).
inline constexpr double orographicSlopeReferenceGradient = 0.008;

// Sea-ice Ice Ih physical constants (Feistel & Wagner 2006, JPCRD 35:1021-1047; Millero & Poisson 1981 / UNESCO EOS-80
// & IOC, SCOR and IAPSO 2010 TEOS-10 reference seawater density 1025.0 kg/m^3; Maykut & Untersteiner 1971, JGR
// 76:1550-1575; Budyko 1969, Tellus 21:611-619; Sellers 1969, JAM 8:392-400; Perovich 1996, CRREL Monograph 96-1;
// docs/credits.md). Annual-mean full perennial sea-ice threshold is 263.15 K (-10 C; Budyko 1969; North 1975) with
// cell-average pack-ice Bond albedo 0.50 (bare/melting with leads) to 0.62 (cold consolidated pack ice).
inline constexpr double waterLatentHeatOfFusionJoulesPerKilogram =
    columnAtmosphere::waterLatentHeatOfFusionJoulesPerKilogram;
inline constexpr double seaIceDensityKilogramsPerCubicMeter = 916.7;
inline constexpr double referenceSeawaterDensityKilogramsPerCubicMeter = 1025.0;
inline constexpr double seaIceThermalConductivityWattsPerMeterKelvin = 2.1;
inline constexpr double seaIceFreezingOnsetTemperatureKelvin = 273.15;
inline constexpr double seaIceFullCoverTemperatureKelvin = 263.15;
inline constexpr double seaIceColdSnowAlbedoTemperatureKelvin = 258.15;
inline constexpr double seaIceSeawaterFreezingPointKelvin = 271.35;
inline constexpr double temperatePolarOceanHeatFluxWattsPerSquareMeter = 10.0;
inline constexpr double minimumGeothermalIceBaseHeatFluxWattsPerSquareMeter = 0.05;
inline constexpr double openOceanBondAlbedo = 0.06;
inline constexpr double bareSeaIceBondAlbedo = 0.50;
inline constexpr double coldSnowCoveredSeaIceBondAlbedo = 0.62;
inline constexpr double waterSurfaceAlbedoOpticalDepthMeters = 0.5;
inline constexpr double archimedesSeaIceDraftRatio =
    seaIceDensityKilogramsPerCubicMeter / referenceSeawaterDensityKilogramsPerCubicMeter;
inline constexpr double archimedesSeaIceFreeboardRatio = 1.0 - archimedesSeaIceDraftRatio;

// Deterministic sentinel indices for depression merge-tree topology.
inline constexpr std::uint32_t invalidDepressionNodeIndex = std::numeric_limits<std::uint32_t>::max();
inline constexpr std::uint32_t invalidHydrologicCellIndex = std::numeric_limits<std::uint32_t>::max();

} // namespace derivean::simulation::columnHydrosphere
