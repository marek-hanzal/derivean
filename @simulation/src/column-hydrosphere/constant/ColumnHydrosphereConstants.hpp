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
inline constexpr double atmosphericMoistureResidenceTimeSeconds = 9.0 * chronology::secondsPerJulianDay;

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

// Steady-state Budyko (1974) aridity index bounds, closed-basin evaporite geometry scales, and diagnostic terrestrial
// cryosphere mass-balance constants (Jennings et al. 2018 rain-snow transition; Hock 2003 degree-day melt factor).
inline constexpr double maximumBudykoAridityIndex = 100.0;
inline constexpr double budykoAridityDenominatorFloorMetersPerSecond = 1.0e-15;
inline constexpr double evaporiteShallowWaterCeilingMeters = 15.0;
inline constexpr double evaporiteMaximumBasinFloorThicknessMeters = 300.0;
inline constexpr double cryosphereSnowfallTransitionLowerKelvin = 271.15;
inline constexpr double cryosphereSnowfallTransitionUpperKelvin = 276.0;
inline constexpr double cryosphereAnnualMeltOnsetKelvin = 266.0;
inline constexpr double cryosphereAnnualMeltRampLowerKelvin = 264.0;
inline constexpr double cryosphereAnnualMeltRampUpperKelvin = 274.0;
inline constexpr double cryosphereDegreeDayMeltRateMetersPerSecondKelvin = 2.0e-8;
inline constexpr double cryosphereMechanicalAblationFloorMetersPerSecond = 0.02 / chronology::secondsPerJulianYear;
inline constexpr double cryosphereFirnSupplyScaleMetersPerSecond = 0.05 / chronology::secondsPerJulianYear;
inline constexpr double cryosphereGlacierFullCoverTemperatureKelvin = 265.0;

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
// Snow blanket thermal insulation and annual-mean seasonal summer surface ablation flux on multi-year sea ice (Maykut
// & Untersteiner 1971, JGR 76(6):1550-1575, Table 1 & standard central Arctic equilibrium h_eq ~ 2.9-3.5 m at F_w = 2
// W/m^2, k_s = 0.31 W/(m*K), h_s ~ 0.30 m, annual summer surface ablation ~0.40 m/yr = 3.9 W/m^2 equivalent flux;
// Warren et al. 1999, J. Climate 12:1814-1829; docs/credits.md). Seasonal ablation scales with
// temperateOceanCirculation so Snowball Earth oceans (circ -> 0) still thicken to geothermal-flux-limited
// kilometer-scale sea ice.
inline constexpr double seaIceSnowThermalConductivityWattsPerMeterKelvin = 0.31;
inline constexpr double seaIceMaximumSnowBlanketThicknessMeters = 0.30;
inline constexpr double seaIceSnowToIceThicknessRatio = 0.10;
inline constexpr double seaIceSeasonalSurfaceAblationHeatFluxWattsPerSquareMeter = 3.9;
// Multi-year pack-ice dynamic wind/gyre export residence timescale (~8 yr; Kwok, Cunningham & Pang 2004, JGR
// 109(C1):C01009; Hibler 1979): exports polar pack ice into lower-latitude melt zones on open temperate oceans
// (vanishing identically in ice-locked Snowball Earth as temperateOceanCirculation -> 0).
inline constexpr double seaIceTemperateDriftExportTimescaleSeconds = 8.0 * chronology::secondsPerJulianYear;
inline constexpr double seaIceFreezingOnsetTemperatureKelvin = 273.15;
inline constexpr double seaIceFullCoverTemperatureKelvin = 263.15;
inline constexpr double seaIceColdSnowAlbedoTemperatureKelvin = 258.15;
inline constexpr double seaIceSeawaterFreezingPointKelvin = 271.35;
inline constexpr double temperatePolarOceanHeatFluxWattsPerSquareMeter = 10.0;
inline constexpr double minimumGeothermalIceBaseHeatFluxWattsPerSquareMeter = 0.05;
inline constexpr double openOceanBondAlbedo = 0.06;
inline constexpr double bareSeaIceBondAlbedo = 0.50;
inline constexpr double coldSnowCoveredSeaIceBondAlbedo = 0.62;
// Terrestrial snowpack broadband surface Bond albedo (Sellers 1969; Hartmann 2016; docs/credits.md).
inline constexpr double terrestrialSnowSurfaceBondAlbedo = 0.65;
inline constexpr double waterSurfaceAlbedoOpticalDepthMeters = 0.5;
inline constexpr double archimedesSeaIceDraftRatio =
    seaIceDensityKilogramsPerCubicMeter / referenceSeawaterDensityKilogramsPerCubicMeter;
inline constexpr double archimedesSeaIceFreeboardRatio = 1.0 - archimedesSeaIceDraftRatio;
// Finite-time Stefan (1891) / Maykut & Untersteiner (1971) / Maykut (1978, JGR 83(C7):3646-3658) sea-ice conduction
// and air-sea turbulent + radiative transfer bounds (h_air ~ 25 W/(m^2*K), equivalent thin-lead thickness
// h_lead = k_ice / h_air = 0.084 m -> <= 14 cm/day open-lead freezing at -20 C, <= 7 cm/day melt at +10 C).
inline constexpr double seaIceAirSeaHeatTransferCoefficientWattsPerSquareMeterKelvin = 25.0;
inline constexpr double seaIceMinimumLeadConductionThicknessMeters =
    seaIceThermalConductivityWattsPerMeterKelvin / seaIceAirSeaHeatTransferCoefficientWattsPerSquareMeterKelvin;
// Hibler (1979, JPO 9(4):815-846, Section 4, Eq. 6 & Table 1) continuum sea-ice cover consolidation thickness
// h_0 = 1.0 m governing open-lead concentration growth dA/dt = (f(0) / h_0) * (A_eq - A) and melt concentration decay.
inline constexpr double seaIceCoverConsolidationThicknessMeters = 1.0;

// Grounded continental ice-sheet Vialov (1958) / Cuffey & Paterson (2010 Table 3.4 Eq. 3.35 & Ch. 8 Eq. 8.3, 8.35)
// Shallow Ice Approximation parameters: basal yield shear stress tau_0 = 100 kPa, Arrhenius Glen n = 3 reference flow
// rate A*(263.15 K) = 3.5e-25 Pa^-3/s with cold/warm activation energies 60/115 kJ/mol, characteristic continental
// sheet half-width L_ice = clamp(0.08 * R_planet, 100 km, 800 km) -> ~2-3.5 km equilibrium domes on Earth.
inline constexpr double continentalIceBasalYieldShearStressPascals = 100'000.0;
inline constexpr double continentalIceGlenReferenceTemperatureKelvin = 263.15;
inline constexpr double continentalIceGlenReferenceFlowRatePerPascalCubedSecond = 3.5e-25;
inline constexpr double continentalIceGlenColdActivationEnergyJoulesPerMole = 60'000.0;
inline constexpr double continentalIceGlenWarmActivationEnergyJoulesPerMole = 115'000.0;
inline constexpr double continentalIceHalfWidthPlanetRadiusFraction = 0.08;
inline constexpr double continentalIceMinimumHalfWidthMeters = 100'000.0;
inline constexpr double continentalIceMaximumHalfWidthMeters = 800'000.0;
inline constexpr double continentalIceCoverScaleThicknessMeters = 400.0;
inline constexpr double continentalIceMinimumCreepRetreatRateMetersPerSecond = 0.01 / chronology::secondsPerJulianYear;

// Deterministic sentinel indices for depression merge-tree topology.
inline constexpr std::uint32_t invalidDepressionNodeIndex = std::numeric_limits<std::uint32_t>::max();
inline constexpr std::uint32_t invalidHydrologicCellIndex = std::numeric_limits<std::uint32_t>::max();

} // namespace derivean::simulation::columnHydrosphere
