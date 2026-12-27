#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"

namespace derivean::simulation::columnErosion {

// Stock & Montgomery (1999) JGR 104(B3):4983-4993 and Sklar & Dietrich (2001) Geology 29:1087-1090 lithology
// erodibility multipliers K_lith spanning ~26.7x from unlithified mud (12.0) to intact basalt (0.45), with ~5.38x
// contrast between lithified shale (3.5) and lithified quartz sandstone (0.65).
inline constexpr double unlithifiedFineSiliciclasticErodibilityFactor = 12.0;
inline constexpr double unlithifiedSoilRegolithErodibilityFactor = 10.0;
inline constexpr double lithifiedShaleErodibilityFactor = 3.5;
inline constexpr double unlithifiedCoarseSiliciclasticErodibilityFactor = 6.0;
inline constexpr double lithifiedSandstoneErodibilityFactor = 0.65;
inline constexpr double carbonateMechanicalErodibilityFactor = 0.80;
inline constexpr double crystallineFelsicErodibilityFactor = 0.55;
inline constexpr double crystallineBasaltErodibilityFactor = 0.45;
inline constexpr double lithologyCoverFullMaskThicknessMeters = 100.0;

// Humid carbonate chemical karst dissolution enhancement proportional to runoff and (P_CO2 / P_ref)^0.3
// (Morse & Mackenzie 1990; Ford & Williams 2007).
inline constexpr double carbonateChemicalKarstDissolutionGain = 1.60;
inline constexpr double carbonateKarstReferenceRunoffMetersPerSecond = 0.50 / chronology::secondsPerJulianYear;
inline constexpr double carbonateKarstReferenceCarbonDioxidePressurePascals = 40.0;
inline constexpr double carbonateKarstCarbonDioxideExponent = 0.30;
inline constexpr double maximumCarbonateKarstCarbonDioxideFactor = 4.0;

// Paola, Heller & Angevine (1992) clastic sorting energy weights & gentle downstream Sternberg comminution.
inline constexpr double fluvialHopCoarseComminutionFraction = 0.06;
inline constexpr double fluvialReferenceSortingSlopeGradient = 0.008;
inline constexpr double coastalCoarseSortingEnergyFactor = 0.85;
inline constexpr double glacialCoarseSortingEnergyFactor = 0.45;
inline constexpr double coastalDeltaCoarseAdjacentShelfSplitFraction = 0.25;
inline constexpr double coastalDeltaFineAdjacentShelfSplitFraction = 0.55;

// Walderhaug (1996) AAPG Bull. 80:731-745 semigroup exponential burial/thermal diagenesis and smooth amphibolite /
// magmatic recrystallization reset back to crystalline basement.
inline constexpr double referenceSedimentDiagenesisTimescaleSeconds = 60.0e6 * chronology::secondsPerJulianYear;
inline constexpr double diagenesisBurialDepthScaleMeters = 600.0;
inline constexpr double diagenesisReferenceTemperatureKelvin = 300.0;
inline constexpr double diagenesisThermalAccelerationScaleKelvin = 120.0;
inline constexpr double metamorphicRecrystallizationLowerTemperatureKelvin = 773.0;
inline constexpr double metamorphicRecrystallizationUpperTemperatureKelvin = 973.0;
inline constexpr double metamorphicRecrystallizationTimescaleSeconds = 2.0e6 * chronology::secondsPerJulianYear;
inline constexpr double magmaticLithologyResetLiquidFractionLowerThreshold = 0.05;
inline constexpr double magmaticLithologyResetLiquidFractionUpperThreshold = 0.25;
inline constexpr double magmaticLithologyResetTimescaleSeconds = 1.0e5 * chronology::secondsPerJulianYear;

// Karátson, Thouret, Moriya & Lomoschitz (1999) Bull. Volcanol. 61:174-193 semigroup exponential topographic decay of
// dormant volcanic edifice morphology into ordinary igneous bedrock/batholiths driven by local subaerial liquid
// precipitation (~0.79 m/yr temperate Earth humid reference; conserved basalt and felsic masses are untouched;
// airless, arid, frozen, and submerged seamount edifices are preserved). The 5 m submergence taper, 266-275 K liquid
// climate transition, and [0, 3]x precipitation clamp are DeRivean continuous boundary regularizations around the
// Karátson et al. (1999) 25/50 Myr humid subaerial timescales.
inline constexpr double felsicVolcanicEdificeTopographicDecayTimescaleSeconds =
    25.0e6 * chronology::secondsPerJulianYear;
inline constexpr double maficVolcanicEdificeTopographicDecayTimescaleSeconds =
    50.0e6 * chronology::secondsPerJulianYear;
inline constexpr double volcanicEdificeReferencePrecipitationMetersPerSecond = 2.5e-8;
inline constexpr double volcanicEdificeSubaerialSubmergenceDepthMeters = 5.0;
inline constexpr double volcanicEdificeLiquidClimateLowerTemperatureKelvin = 266.0;
inline constexpr double volcanicEdificeLiquidClimateUpperTemperatureKelvin = 275.0;
inline constexpr double volcanicEdificeMaximumHydrologicIntensityFactor = 3.0;
inline constexpr double volcanicEdificeTopographicDecayZeroSnapMeters = 1.0e-3;

// Warren (2010) Earth-Sci. Rev. 98:217-268 endorheic playa evaporite solute precipitation (~150 mg/L) and humid or
// marine dissolution timescale (~1 Myr).
inline constexpr double evaporiteRunoffSoluteConcentrationKilogramsPerCubicMeter = 0.15;
inline constexpr double evaporiteDissolutionTimescaleSeconds = 1.0e6 * chronology::secondsPerJulianYear;
inline constexpr double evaporiteHumidDissolutionUpperAridityIndex = 0.80;
inline constexpr double evaporiteHumidDissolutionLowerAridityIndex = 0.30;
inline constexpr double evaporiteBrineFreezingTemperatureKelvin = 268.0;

// Hallet (1979, 1996), Hallet, Hunter & Bogen (1996), Braun, Zwartz & Tomkin (1999), Herman et al. (2015, Science
// 350:193-195), and Cuffey & Paterson (2010) regional-scale subglacial abrasion/quarrying and marine fjord flotation
// grounding constants. Regional cell-mean K_g = 2.0e-8 yr/m (accounting for valley-trough width fraction within macro
// Voronoi cells) reproduces ~0.1-0.3 mm/yr alpine granite denudation, ~1-3 mm/yr fractured coastal fjord incision, and
// ~0.005 mm/yr cratonic shield erosion while capping cell-mean marine overdeepening at 450 m below sea level.
inline constexpr double glacierIceDensityKilogramsPerCubicMeter = 917.0;
inline constexpr double glacierFlotationGroundingDepthRatio =
    glacierIceDensityKilogramsPerCubicMeter / columnHydrosphere::referenceSeawaterDensityKilogramsPerCubicMeter;
inline constexpr double maximumGlacialFlotationGroundingDepthMeters = 450.0;
inline constexpr double glacierBasalYieldStressPascals = 1.0e5;
inline constexpr double maximumPlasticGlacierThicknessMeters = 3'000.0;
inline constexpr double minimumGlacierSlopeForPlasticThickness = 0.004;
inline constexpr double glacierDrivingReliefLowerMeters = 200.0;
inline constexpr double glacierDrivingReliefUpperMeters = 900.0;
inline constexpr double glacierOutletFluxPresenceScaleMetersPerSecond = 0.05 / chronology::secondsPerJulianYear;
inline constexpr double glacierTemperateSlidingLowerTemperatureKelvin = 245.0;
inline constexpr double glacierTemperateSlidingUpperTemperatureKelvin = 266.0;
inline constexpr double maximumGlacierBasalSlidingSpeedMetersPerSecond = 300.0 / chronology::secondsPerJulianYear;
inline constexpr double halletGlacialAbrasionCoefficientSecondsPerMeter = 2.0e-8 * chronology::secondsPerJulianYear;
inline constexpr double glacialBrittleDamageQuarryingGain = 1.5;
inline constexpr double glacialCratonicKeelResistanceGain = 4.0;
inline constexpr double maximumGlacialDonorCrustFractionPerSubstep = 0.12;

} // namespace derivean::simulation::columnErosion
