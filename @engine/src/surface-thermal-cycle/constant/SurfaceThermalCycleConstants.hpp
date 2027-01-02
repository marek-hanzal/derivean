#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <numbers>

namespace derivean::engine::surfaceThermalCycle {

// Astronomical reference constants for seasonal and diurnal harmonic energy balance (North & Coakley 1979;
// North, Mengel & Short 1983; Hartmann 2016; docs/credits.md).
inline constexpr double earthTropicalYearSeconds =
    365.2422 * static_cast<double>(simulation::chronology::secondsPerJulianDay);
inline constexpr double earthReferenceSolarDaySeconds = 86'400.0;
inline constexpr double fullCircleRadians = 2.0 * std::numbers::pi;
inline constexpr double minimumOrbitalPeriodSeconds = 3'600.0;
inline constexpr double minimumSolarDaySeconds = 60.0;

// Radiative and thermodynamic reference constants (Stefan-Boltzmann, seawater heat capacity, dry-air c_p).
inline constexpr double referenceSurfaceThermalEmissivity = 0.95;
inline constexpr double referenceSeawaterDensityKilogramsPerCubicMeter =
    simulation::columnHydrosphere::referenceSeawaterDensityKilogramsPerCubicMeter;
inline constexpr double referenceSeawaterSpecificHeatJoulesPerKilogramKelvin = 3'990.0;
inline constexpr double referenceSeawaterVolumetricHeatCapacityJoulesPerCubicMeterKelvin =
    referenceSeawaterDensityKilogramsPerCubicMeter * referenceSeawaterSpecificHeatJoulesPerKilogramKelvin;
inline constexpr double referenceDryAirSpecificHeatJoulesPerKilogramKelvin = 1'004.0;
inline constexpr double referenceStandardAtmospherePascals = simulation::columnAtmosphere::standardAtmospherePascals;
inline constexpr double referenceAtmosphericPressureActivationUpperPascals = 2'000.0;
inline constexpr double minimumPhysicalTemperatureKelvin =
    simulation::material::cosmicMicrowaveBackgroundTemperatureKelvin;

// Seasonal energy-balance mixed-layer depth, lateral eddy restoring conductance, and maritime advection coupling
// (North & Coakley 1979, JAS 36:1189-1204; North, Mengel & Short 1983, JGR 88:6576-6586; Hartmann 2016;
// docs/credits.md).
inline constexpr double seasonalSurfaceFluidMixedLayerMaximumDepthMeters = 45.0;
inline constexpr double seasonalSeaIceInsulationReductionFraction = 0.85;
inline constexpr double seasonalHemisphericEddyRestoringConductanceWattsPerSquareMeterKelvin = 1.2;
inline constexpr double seasonalContinentalExchangeConductanceWattsPerSquareMeterKelvin = 2.0;
inline constexpr double seasonalMaritimeAdvectionMaximumBlendWeight = 0.65;
inline constexpr double seasonalCloudTopOfAtmosphereAlbedoSlope = 0.45;
inline constexpr double seasonalCloudSurfaceAlbedoShieldingFraction = 0.50;
inline constexpr double seasonalMinimumTopOfAtmosphereAlbedo = 0.05;
inline constexpr double seasonalMaximumTopOfAtmosphereAlbedo = 0.90;

// Diurnal force-restore / semi-infinite thermal admittance constants (Carslaw & Jaeger 1959; Deardorff 1978,
// JGR 83:1889-1903; Dai, Trenberth & Karl 1999, J. Climate 12:2451-2473; Putzig et al. 2005; Hartmann 2016;
// docs/credits.md).
inline constexpr double drySubstrateThermalInertiaJoulesPerSquareMeterKelvinRootSecond = 750.0;
inline constexpr double poreMoistureThermalInertiaGainJoulesPerSquareMeterKelvinRootSecond = 1'350.0;
inline constexpr double snowpackThermalInertiaJoulesPerSquareMeterKelvinRootSecond = 380.0;
inline constexpr double snowpackFullInsulationMassKilogramsPerSquareMeter = 20.0;
inline constexpr double consolidatedIceThermalInertiaJoulesPerSquareMeterKelvinRootSecond = 2'050.0;

inline constexpr double diurnalSurfaceFluidMixedLayerMaximumDepthMeters = 2.0;
inline constexpr double diurnalAtmosphericBoundaryLayerColumnFraction = 0.012;
inline constexpr double diurnalSilicateMeltMixedLayerHeatCapacityJoulesPerSquareMeterKelvin = 6.7e6;
inline constexpr double seasonalSilicateMeltMixedLayerHeatCapacityJoulesPerSquareMeterKelvin = 1.2e8;
inline constexpr double diurnalSensibleHeatTransferReferenceConductanceWattsPerSquareMeterKelvin = 14.0;
inline constexpr double diurnalSensibleHeatPressureRootMaximumScale = 4.0;
inline constexpr double diurnalLatentEvaporationReferenceConductanceWattsPerSquareMeterKelvin = 22.0;
inline constexpr double diurnalLatentEvaporationLowerTemperatureKelvin = 250.0;
inline constexpr double diurnalLatentEvaporationUpperTemperatureKelvin = 295.0;
inline constexpr double diurnalCanopyEvaporativeCouplingWeight = 0.70;
inline constexpr double diurnalGreenhouseSkinDampingWeight = 0.55;
inline constexpr double diurnalCloudLongwaveBlanketingWeight = 0.45;
inline constexpr double diurnalCloudShortwaveAttenuationFraction = 0.65;
inline constexpr double diurnalMaritimeAdvectionMaximumBlendWeight = 0.72;
inline constexpr double solarEclipseThermalCoolingAmplitudeFraction = 0.35;
inline constexpr double solarEclipseEffectiveFrequencyMultiplier = 2.5;

// Cryosphere phase thresholds (Jennings et al. 2018 rain-to-snow transition; Hock 2003 degree-day melt;
// Millero & Poisson 1981 saline freezing point; docs/credits.md).
inline constexpr double freshwaterFreezingTemperatureKelvin = 273.15;
inline constexpr double salineFluidFreezingTemperatureKelvin =
    simulation::columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin;
inline constexpr double precipitationSnowfallTransitionLowerKelvin =
    simulation::columnHydrosphere::cryosphereSnowfallTransitionLowerKelvin;
inline constexpr double precipitationSnowfallTransitionUpperKelvin =
    simulation::columnHydrosphere::cryosphereSnowfallTransitionUpperKelvin;
inline constexpr double surfaceFrostLowerTemperatureKelvin = 269.15;
inline constexpr double surfaceFrostUpperTemperatureKelvin = 273.65;
inline constexpr double surfaceCryosphereMeltFullTemperatureKelvin = 283.15;
inline constexpr double surfaceFluidFreezeFullDeltaKelvin = 3.0;
inline constexpr double surfaceFluidFreezeOnsetMarginKelvin = 0.5;
inline constexpr double shallowSurfaceFluidDepthScaleMeters = 20.0;

// Regional surface-fluid advection kernel length scale [m] for resolution-independent maritime thermal buffering
// (North, Mengel & Short 1983; Hartmann 2016; docs/credits.md).
inline constexpr double regionalSurfaceFluidAdvectionLengthMeters = 250'000.0;
inline constexpr double regionalSurfaceFluidSearchRadiusMultiplier = 2.5;
inline constexpr double regionalSurfaceFluidDeepWaterThresholdMeters = 20.0;
inline constexpr double regionalSurfaceFluidSeaIceReductionFraction = 0.75;

// Molten silicate decoupling envelope where geothermal / radiative magma fluxes govern skin temperature.
inline constexpr double moltenThermalCycleAttenuationLowerKelvin = 420.0;
inline constexpr double moltenThermalCycleAttenuationUpperKelvin = 620.0;

} // namespace derivean::engine::surfaceThermalCycle
