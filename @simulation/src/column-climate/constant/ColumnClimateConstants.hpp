#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"

#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnClimate {

// Reference Earth sidereal angular rotation rate Omega [rad/s] matching PlanetaryOrbitConfiguration (Vallis 2017;
// Holton & Hakim 2013; docs/credits.md).
inline constexpr double referenceEarthRotationRateRadiansPerSecond = 7.2921159e-5;

// Matsuno-Gill lower-troposphere thermal-wind & boundary-layer Ekman balance constants (Gill 1980 QJRMS 106; Gill 1982;
// Lindzen & Nigam 1987 JAS 44 Eq. 5; Holton & Hakim 2013; Vallis 2017; docs/credits.md):
//   r_f * u' + f * (n x u') = alpha_p * grad_s(T*)
//   r_f = 2.0e-5 s^-1, alpha_p = thermalPressureDepthFactor * R_air (~86.1 m^2 s^-2 K^-1 on 1-bar Earth, yielding
//   ~4-5 m/s subtropical anticyclone / monsoon deflection for ~10 K land-sea contrast over 2,500 km at 30 deg).
inline constexpr double planetaryBoundaryLayerRayleighFrictionPerSecond = 2.0e-5;
inline constexpr double matsunoGillThermalPressureDepthFactor = 0.30;
inline constexpr double thermalAnomalySmoothingLengthMeters = 1.8e6;
inline constexpr double matsunoGillPerturbationReferenceSpeedRatio = 1.5;
inline constexpr double thermalAnomalyMinimumSpanKelvin = 1.0e-6;
inline constexpr double referenceBaroclinicTemperatureGradientKelvinPerMeter = 1.0e-5;
inline constexpr double baroclinicThermalWindVelocityBoostAmplitude = 0.35;
inline constexpr std::uint32_t zonalTemperatureLatitudeNodeCount = 19U;

// Boundary-layer Bowen-ratio land-ocean diabatic sensible-heating contrast for Matsuno-Gill wind forcing (Gill 1980;
// Rodwell & Hoskins 2001; North, Mengel & Short 1983; docs/credits.md): warm dry subaerial land (Bowen ratio ~1-5)
// partitions far more net radiation into lower-troposphere sensible heating than evaporatively buffered open ocean
// (Bowen ratio ~0.12), while cold high-latitude snow-prone continents (< 268 K) form radiative continental highs.
inline constexpr double landBowenContrastMinimumWetAreaFraction = 0.01;
inline constexpr double landBowenContrastFullWetAreaFraction = 0.15;
inline constexpr double warmDryLandBowenDiabaticForcingKelvin = 13.5;
inline constexpr double warmDryLandBowenLowerTemperatureKelvin = 248.0;
inline constexpr double warmDryLandBowenUpperTemperatureKelvin = 278.0;
inline constexpr double landBowenVegetationTranspirationReduction = 0.35;
inline constexpr double coldContinentRadiativeHighForcingKelvin = 4.0;
inline constexpr double coldContinentRadiativeHighLowerTemperatureKelvin = 235.0;
inline constexpr double coldContinentRadiativeHighUpperTemperatureKelvin = 262.0;

// Resolution-independent dimensionless mountain-height (inverse Froude number H_hat = N * Delta_h / max(U, 2 m/s))
// orographic wind blocking and streamfunction ridge deflection (Smith & Barstad 2004; Roe 2005; docs/credits.md).
inline constexpr double orographicBruntVaisalaFrequencyPerSecond = 0.01;
inline constexpr double orographicBlockingMinimumWindSpeedMetersPerSecond = 2.0;
inline constexpr double orographicProminenceSlopeScale = 0.003;
inline constexpr double orographicBoundaryLayerClearanceLowerMeters = 350.0;
inline constexpr double orographicBoundaryLayerClearanceUpperMeters = 850.0;
inline constexpr double orographicStreamfunctionDeflectionLowerMeters = 800.0;
inline constexpr double orographicStreamfunctionDeflectionUpperMeters = 3500.0;
inline constexpr double orographicStreamfunctionDeflectionBlendStrength = 0.85;
inline constexpr std::uint32_t orographicStreamfunctionDeflectionIterations = 6U;

// Effective lower-troposphere moisture and thermal advection depth H_adv [m] (Trenberth 1998; Holton & Hakim 2013).
inline constexpr double atmosphericTroposphereAdvectionScaleHeightMeters = 8.0e3;

// Spherical Stommel-Ekman barotropic ocean gyre and coastal upwelling constants (Stommel 1948 Trans. AGU 29; Sverdrup
// 1947 PNAS 33; Ekman 1905; Large & Pond 1981; Vallis 2017 Ch. 5 & 14; Hartmann 2016; docs/credits.md).
inline constexpr double minimumActiveOceanDepthMeters = 50.0;
inline constexpr std::uint32_t minimumActiveOceanCellCount = 4U;
inline constexpr double stommelMinimumBoundaryLayerWidthMeters = 180'000.0;
inline constexpr double stommelGridSpacingBoundaryLayerFactor = 1.25;
inline constexpr double stommelAquaplanetRegularizationRatio = 1.0e-2;
inline constexpr double oceanThermoclineReferenceDepthMeters = 500.0;
inline constexpr double ekmanEquatorialDampingLatitudeRadians = 5.0 * (std::numbers::pi / 180.0);
inline constexpr double sverdrupVolumeTransportCubicMetersPerSecond = 1.0e6;
inline constexpr double referenceSeawaterDensityKilogramsPerCubicMeter =
    columnHydrosphere::referenceSeawaterDensityKilogramsPerCubicMeter;
inline constexpr double seawaterSpecificHeatCapacityJoulesPerKilogramKelvin = 3990.0;
inline constexpr double oceanEffectiveHeatTransportFraction = 0.25;

// Tropospheric environmental lapse rate and elevation-attenuated greenhouse constants (Robinson & Catling 2012;
// Hartmann 2016; Pierrehumbert 2010; North 1975; Williams & Kasting 1997; docs/credits.md):
//   gamma = min(0.0098, (g / c_p) * moistOrDryFactor * smoothstep(0, 2000 Pa, P_s))
//   yielding ~6.45 K/km on 1-bar wet Earth, ~8.30 K/km on 1-bar dry Earth, and exact 0.0 in vacuum.
inline constexpr double maximumEnvironmentalLapseRateKelvinPerMeter = 0.0098;
inline constexpr double dryEnvironmentalLapseFraction = 0.85;
inline constexpr double moistEnvironmentalLapseFraction = 0.66;
inline constexpr double oceanWetnessLapseBlendUpperAreaFraction = 0.25;
inline constexpr double lapseRatePressureActivationUpperPascals = 2000.0;
inline constexpr double minimumReferenceTemperatureForLapseKelvin = 50.0;
inline constexpr double referenceDryAirSpecificHeatJoulesPerKilogramKelvin = 1004.0;

// Lateral climate thermal transport, terrestrial snow albedo, and atmospheric moisture transport constants (North 1975;
// Sellers 1969; Williams & Kasting 1997; Trenberth 1998; Smith & Barstad 2004 JAS 61; Roe 2005; Frierson et al. 2006;
// Pierrehumbert 2010; Hartmann 2016; Vallis 2017; docs/credits.md).
inline constexpr double atmosphericEddyThermalDiffusivitySquareMetersPerSecond = 8.0e5;
inline constexpr double atmosphericThermalEddyTropicalScale = 0.45;
inline constexpr double atmosphericThermalEddyExtratropicalScale = 1.25;
inline constexpr double atmosphericThermalEddyLatitudeLowerDegrees = 30.0;
inline constexpr double atmosphericThermalEddyLatitudeUpperDegrees = 58.0;
inline constexpr double thermalTopographicBarrierHeightScaleMeters = 6000.0;
inline constexpr double thermalTopographicBarrierMinimumAttenuation = 0.12;
// Lower-troposphere baroclinic eddy active column mass fraction (~400 hPa / 1000 hPa; Peixoto & Oort 1992;
// Hartmann 2016; Vallis 2017) and water-vapor to dry-air scale-height ratio H_q / H_p (~2.5 km / 8.4 km; Trenberth
// 1998; Pierrehumbert 2010) keeping 1-bar Earth dry+moist+ocean total diffusivity aligned with North (1975) 0.44
// W/(m^2*K) without over-flattening tropics or smearing regional coastal anomalies.
inline constexpr double atmosphericBaroclinicEddyColumnMassFraction = 0.40;
inline constexpr double atmosphericWaterVaporScaleHeightRatio = 0.30;
inline constexpr double atmosphericMoistLatentHeatEnhancementCap = 3.5;
inline constexpr double atmosphericHighPressureDiffusivityTransitionBars = 100.0;
inline constexpr double atmosphericHighPressureDiffusivityScaleBars = 150.0;
inline constexpr double atmosphericBoundaryLayerThermalAdvectionFraction = 0.20;
inline constexpr double atmosphericMoistHumidityOverOcean = 0.80;
inline constexpr double atmosphericMoistHumidityOverCoast = 0.65;
inline constexpr double atmosphericMoistHumidityOverLand = 0.45;
inline constexpr double oceanEddyThermalDiffusivitySquareMetersPerSecond = 1500.0;
inline constexpr double oceanThermoclineHeatTransportFraction = 0.42;
inline constexpr double ekmanUpwellingThermalCouplingFraction = 0.25;
inline constexpr double ekmanThermoclineMaximumTemperatureDropKelvin = 10.0;
inline constexpr double ekmanThermoclineSpanTemperatureFraction = 0.35;
inline constexpr double climateBalanceMaximumGeothermalConductanceWattsPerSquareMeterKelvin = 0.5;
inline constexpr double climateBalanceMoltenOrHotSurfaceThresholdKelvin = 900.0;
inline constexpr double oceanBasalHeatFluxConvergenceWeight = 0.4;
inline constexpr double oceanBasalHeatFluxMinimumWattsPerSquareMeter = 2.0;
inline constexpr double oceanBasalHeatFluxMaximumWattsPerSquareMeter = 60.0;
inline constexpr std::uint32_t lateralClimateMaximumNewtonIterations = 12U;
inline constexpr double lateralClimateNewtonStepToleranceKelvin = 1.0e-3;
inline constexpr double lateralClimateNewtonLinearRelativeTolerance = 1.0e-5;
// Eisenstat & Walker (1996, SIAM J. Sci. Comput. 17:16-32) inexact Newton linear-solver forcing bounds.
inline constexpr double lateralClimateEisenstatWalkerMaximumTolerance = 1.0e-2;
inline constexpr double lateralClimateEisenstatWalkerMinimumTolerance = 1.0e-3;
inline constexpr double lateralClimateMaximumRelativeCoolingStepFraction = 0.5;
inline constexpr double atmosphericMoistureDiffusivitySquareMetersPerSecond = 6.0e5;
// Extratropical baroclinic transient-eddy moisture diffusivity enhancement (Hartmann 2016 Ch. 6; Vallis 2017 Ch. 13):
// K_moist stays 6.0e5 m^2/s across tropics/subtropics (<= 28 deg, ~680 km smearing length — half the old 1.2e6) and
// rises smoothly to 2.4e6 m^2/s in high-latitude baroclinic storm tracks (>= 48 deg) to transport synoptic snowfall
// to polar caps without smearing subtropical rain shadows or coastal deserts.
inline constexpr double baroclinicExtratropicalEddyDiffusivityBoost = 3.0;
inline constexpr double baroclinicEddyLatitudeLowerDegrees = 28.0;
inline constexpr double baroclinicEddyLatitudeUpperDegrees = 48.0;
inline constexpr double topographicBarrierLowlandOffsetMeters = 800.0;
inline constexpr double moistureTopographicBarrierHeightScaleMeters = 2200.0;
inline constexpr double moistureTopographicBarrierMinimumAttenuation = 0.05;
inline constexpr double terrestrialSnowMoistureModulationMinimumFactor = 0.12;
inline constexpr double terrestrialSnowMoistureModulationMaximumFactor = 2.5;
// Local humidity cloud-albedo and water-vapor infrared blanketing contrasts (Pierrehumbert 2010 Ch. 4).
inline constexpr double humidityCloudShortwaveAlbedoContrast = 0.035;
inline constexpr double humidityGreenhouseBlanketingContrastFraction = 0.04;
inline constexpr double humidityAnomalyRelativeFloorFraction = 0.15;
inline constexpr double atmosphericMoistureResidenceTimeSeconds =
    columnHydrosphere::atmosphericMoistureResidenceTimeSeconds;

// Deterministic sparse Voronoi BiCGSTAB solver defaults (van der Vorst 1992 SIAM J. Sci. Stat. Comput. 13).
inline constexpr double sparseVoronoiSolverDefaultRelativeTolerance = 1.0e-10;
inline constexpr double stommelOceanSolverRelativeTolerance = 1.0e-6;
inline constexpr std::uint32_t sparseVoronoiSolverDefaultMaximumIterations = 500U;

} // namespace derivean::simulation::columnClimate
