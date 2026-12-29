#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"

namespace derivean::simulation::columnAtmosphere {

using atmosphereState::atmosphericPhotosphereReferenceEmissivity;
using atmosphereState::avogadroConstantPerMole;
using atmosphereState::calciumCarbonateMolarMassKilogramsPerMole;
using atmosphereState::calciumOxideMolarMassKilogramsPerMole;
using atmosphereState::carbonateThermalDecarbonationTemperatureKelvin;
using atmosphereState::carbonDioxideContinuumOpacitySquareMetersPerKilogram;
using atmosphereState::carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::carbonDioxideHotBandThermalExponent;
using atmosphereState::carbonDioxideIncipientMeltFraction;
using atmosphereState::carbonDioxideLogarithmicBandStrength;
using atmosphereState::carbonDioxideLogarithmicReferencePressurePascals;
using atmosphereState::carbonDioxideMeltSolubilityPerPascal;
using atmosphereState::carbonDioxideMolarMassKilogramsPerMole;
using atmosphereState::carbonDioxideRelativeRayleighCrossSection;
using atmosphereState::carbonDioxideStratosphericColumnFraction;
using atmosphereState::carbonMassFractionOfCarbonDioxide;
using atmosphereState::chondriticBolideCarbonDioxideMassFraction;
using atmosphereState::chondriticBolideNitrogenMassFraction;
using atmosphereState::chondriticBolideWaterMassFraction;
using atmosphereState::coldTrapReferenceTemperatureKelvin;
using atmosphereState::continentalWeatheringFreezingLowerKelvin;
using atmosphereState::continentalWeatheringFreezingUpperKelvin;
using atmosphereState::continentalWeatheringPressureExponent;
using atmosphereState::continentalWeatheringReferenceLandFraction;
using atmosphereState::continentalWeatheringReferenceRateKilogramsPerYear;
using atmosphereState::continentalWeatheringTemperatureScaleKelvin;
using atmosphereState::cosmicMicrowaveBackgroundTemperatureKelvin;
using atmosphereState::crustalCarbonateSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::crustalOxidizedOxygenSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::deepMantleCarbonDioxideRetentionFraction;
using atmosphereState::deepMantleNitrogenRetentionFraction;
using atmosphereState::deepMantleSaltRetentionFraction;
using atmosphereState::deepMantleWaterRetentionFraction;
using atmosphereState::dissolvedSilicaSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::earthReferenceAirMolarMassKilogramsPerMole;
using atmosphereState::earthReferenceCarbonDioxideMassFractionOfSilicate;
using atmosphereState::earthReferenceEvaporiteSaltMassFractionOfSilicate;
using atmosphereState::earthReferenceNitrogenMassFractionOfSilicate;
using atmosphereState::earthReferenceOceanMassKilograms;
using atmosphereState::earthReferenceOxygenPartialPressurePascals;
using atmosphereState::earthReferenceRayleighOpticalDepthAtFiveHundredNanometers;
using atmosphereState::earthReferenceSeawaterSalinityMassFraction;
using atmosphereState::earthReferenceSurfaceAreaSquareMeters;
using atmosphereState::earthReferenceSurfaceGravityMetersPerSecondSquared;
using atmosphereState::earthReferenceWaterMassFractionOfSilicate;
using atmosphereState::elementalCarbonMolarMassKilogramsPerMole;
using atmosphereState::evaporiteSaltSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::extremeUltravioletEscapeEfficiencyFactor;
using atmosphereState::extremeUltravioletEvolutionPowerLawExponent;
using atmosphereState::extremeUltravioletSaturationAgeSeconds;
using atmosphereState::mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::mantleWaterExsolutionEnthalpyJoulesPerKilogram;
using atmosphereState::maximumEquilibratingMagmaOceanMantleFraction;
using atmosphereState::maximumSilicateVaporCrustMassFraction;
using atmosphereState::modernSolarExtremeUltravioletFluxAtOneAstronomicalUnitWattsPerSquareMeter;
using atmosphereState::nearInfraredWindowTransitionTemperatureKelvin;
using atmosphereState::nitrogenCollisionInducedOpacitySquareMetersPerKilogram;
using atmosphereState::nitrogenGasSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::nitrogenMeltSolubilityPerPascal;
using atmosphereState::nitrogenMolarMassKilogramsPerMole;
using atmosphereState::nitrogenRelativeRayleighCrossSection;
using atmosphereState::nominalAtmosphericCollisionCrossSectionSquareMeters;
using atmosphereState::nominalExobaseTemperatureKelvin;
using atmosphereState::oceanicSubductableCarbonateFraction;
using atmosphereState::organicCarbonSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::oxygenGasSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::oxygenMassFractionOfCarbonDioxide;
using atmosphereState::oxygenMolarMassKilogramsPerMole;
using atmosphereState::oxygenRelativeRayleighCrossSection;
using atmosphereState::referenceVolcanicMeltFraction;
using atmosphereState::seafloorWeatheringFreezingLowerKelvin;
using atmosphereState::seafloorWeatheringFreezingUpperKelvin;
using atmosphereState::seafloorWeatheringPressureExponent;
using atmosphereState::seafloorWeatheringReferenceRateKilogramsPerYear;
using atmosphereState::seafloorWeatheringTemperatureScaleKelvin;
using atmosphereState::silicateVaporGrayInfraredOpacitySquareMetersPerKilogram;
using atmosphereState::silicateVaporKirchhoffIntercept;
using atmosphereState::silicateVaporKirchhoffLogTerm;
using atmosphereState::silicateVaporKirchhoffSlopeKelvin;
using atmosphereState::silicateVaporLatentHeatJoulesPerKilogram;
using atmosphereState::silicateVaporMolarMassKilogramsPerMole;
using atmosphereState::silicateVaporReferenceTemperatureKelvin;
using atmosphereState::silicateVaporRelativeRayleighCrossSection;
using atmosphereState::silicateVaporSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::simpsonNakajimaContinuumReferenceOpticalDepth;
using atmosphereState::simpsonNakajimaPowerMeanExponent;
using atmosphereState::simpsonNakajimaReferenceOutgoingLongwaveRadiationWattsPerSquareMeter;
using atmosphereState::standardAtmospherePascals;
using atmosphereState::stoichiometricCarbonateCationMassPerCarbonDioxideMass;
using atmosphereState::stoichiometricCarbonateMassPerCarbonDioxideMass;
using atmosphereState::stratosphericCarbonDioxideBandStrength;
using atmosphereState::stratosphericTriatomicAdiabaticExponent;
using atmosphereState::subductionCarbonateArcDecarbonationFraction;
using atmosphereState::supplyLimitedWeatheringMaximumMultiple;
using atmosphereState::volcanicCarbonDioxideDegassingFraction;
using atmosphereState::volcanicNitrogenDegassingFraction;
using atmosphereState::volcanicSaltDegassingFraction;
using atmosphereState::volcanicWaterDegassingFraction;
using atmosphereState::waterBoilingPointTemperatureKelvin;
using atmosphereState::waterCriticalPointPressurePascals;
using atmosphereState::waterCriticalPointTemperatureKelvin;
using atmosphereState::waterLatentHeatAtBoilingJoulesPerKilogram;
using atmosphereState::waterLatentHeatOfFusionJoulesPerKilogram;
using atmosphereState::waterMeltSolubilityPerRootPascal;
using atmosphereState::waterMolarMassKilogramsPerMole;
using atmosphereState::waterTriplePointPressurePascals;
using atmosphereState::waterTriplePointTemperatureKelvin;
using atmosphereState::waterVaporDimerContinuumRollOffTemperatureKelvin;
using atmosphereState::waterVaporEnthalpyZeroOffsetJoulesPerKilogram;
using atmosphereState::waterVaporLogarithmicBandStrength;
using atmosphereState::waterVaporLogarithmicReferencePressurePascals;
using atmosphereState::waterVaporRelativeRayleighCrossSection;
using atmosphereState::waterVaporSelfContinuumOpacitySquareMetersPerKilogram;
using atmosphereState::waterVaporSpecificHeatJoulesPerKilogramKelvin;
using atmosphereState::waterWatsonLatentHeatExponent;
using atmosphereState::waterWatsonRegularizationOffset;
using atmosphereState::weatheringReferenceCarbonDioxidePressurePascals;
using atmosphereState::weatheringReferenceTemperatureKelvin;

// Geothermal regional/burial metamorphic carbonate decarbonation (CaCO3 + SiO2 -> CaSiO3 + CO2; Sleep & Zahnle 2001;
// Berner 2004; Foley 2015; Krissansen-Totton et al. 2018; Plank & Manning 2019; docs/credits.md): modern Earth ~60 bar
// (~3.3e20 kg) crustal carbonate reservoir recycles via regional/subduction metamorphism at ~2.3 Tmol/yr (~1.0e11 kg
// CO2/yr -> k_0 = 3.0e-10 /yr at modern geothermal heat flux q_0 = 0.087 W/m^2, complementing resolved ridge & arc
// outgassing), with weak heat-flux exponent 0.25 (Krissansen-Totton et al. 2018 Table S1) above resolved arc cycling.
inline constexpr double referenceModernGeothermalBasalHeatFluxWattsPerSquareMeter = 0.087;
inline constexpr double referenceMetamorphicCarbonateDecarbonationRatePerYear = 3.0e-10;
inline constexpr double metamorphicDecarbonationHeatFluxExponent = 0.25;
inline constexpr double maximumMetamorphicDecarbonationHeatFluxScale = 2.5;
inline constexpr double referenceTectonicTurnoverHalfSaturationKilogramsPerYear = 2.0e11;

// Deep-mantle subduction regassing of H2O and N2 carried in hydrated altered oceanic crust, serpentinized lithospheric
// mantle, and ammonium-bearing seafloor clays/metasediments past arc dehydration (Rupke et al. 2004, EPSL 223:17-34;
// Hirschmann 2006, AREPS 34:629-653; van Keken et al. 2011, JGR 116:B01401; Busigny, Cartigny & Philippot 2011, GCA
// 75:7502-7521; Johnson & Goldblatt 2015, ESR 148:150-173; docs/credits.md):
//  - H2O: 0.15 wt% net past-arc deep-mantle return per kg modern cold hydrated basalt (~0.9-1.2e11 kg/yr, matching
//         steady-state MORB/hotspot H2O outgassing), attenuated exponentially for hotter Archean mantle temperatures
//         (T_m > 1600 K, e-folding scale 120 K; Rupke et al. 2004 Fig. 8 antigorite dehydration).
//  - N2:  2.5 ppm net past-arc deep-mantle return per kg modern cold hydrated basalt (~1.5e8 kg/yr at 0.79 bar N2,
//         matching modern MORB N2 outgassing), attenuated by the same thermal slab devolatilization factor and scaled
//         by a Michaelis-Menten partial-pressure factor around modern reference nitrogen partial pressure (79 kPa).
inline constexpr double subductedBasaltDeepMantleWaterMassFraction = 0.0015;
inline constexpr double subductedBasaltDeepMantleNitrogenMassFraction = 2.5e-6;
inline constexpr double slabDehydrationReferenceMantleTemperatureKelvin = 1600.0;
inline constexpr double slabDehydrationTemperatureScaleKelvin = 120.0;
inline constexpr double nitrogenSubductionReferencePartialPressurePascals = 79'000.0;
inline constexpr double maximumStepSubductionSurfaceWaterDrawdownFraction = 0.90;

} // namespace derivean::simulation::columnAtmosphere
