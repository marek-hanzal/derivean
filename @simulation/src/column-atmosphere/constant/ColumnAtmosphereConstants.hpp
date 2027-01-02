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
//  - H2O: 0.25 wt% net past-arc deep-mantle return per kg modern cold hydrated basalt (~1.5e11 kg/yr at modern
//         ~6e13 kg/yr oceanic crust subduction, within the ~1-6.8e11 kg/yr past-arc deep-mantle flux range of Rupke et
//         al. 2004, Hirschmann 2006, and van Keken et al. 2011; enables secular ocean drawdown as cooling mantle water
//         storage capacity triples per Dong et al. 2021), attenuated exponentially for hotter Archean mantle
//         temperatures (T_m > 1600 K, e-folding scale 120 K; Rupke et al. 2004 Fig. 8 antigorite dehydration).
//  - N2:  2.5 ppm net past-arc deep-mantle return per kg modern cold hydrated basalt (~1.5e8 kg/yr at 0.79 bar N2,
//         matching modern MORB N2 outgassing), attenuated by the same thermal slab devolatilization factor and scaled
//         by a Michaelis-Menten partial-pressure factor around modern reference nitrogen partial pressure (79 kPa).
inline constexpr double subductedBasaltDeepMantleWaterMassFraction = 0.0025;
inline constexpr double subductedBasaltDeepMantleNitrogenMassFraction = 2.5e-6;
inline constexpr double slabDehydrationReferenceMantleTemperatureKelvin = 1600.0;
inline constexpr double slabDehydrationTemperatureScaleKelvin = 120.0;
inline constexpr double nitrogenSubductionReferencePartialPressurePascals = 79'000.0;
inline constexpr double maximumStepSubductionSurfaceWaterDrawdownFraction = 0.90;

// Temperature- and mantle-mass-dependent deep-mantle / transition-zone nominally anhydrous mineral water storage
// capacity inaccessible to shallow upper-mantle MORB/arc degassing (Dong, Fischer, Stixrude & Lithgow-Bertelloni 2021,
// AGU Advances 2:e2020AV000323, DOI 10.1029/2020AV000323; Hirschmann 2018, EPSL 502:262-273; Bolfan-Casanova 2005,
// Mineral. Mag. 69(3):229-257, DOI 10.1180/0026461056930248; Hirschmann 2006, AREPS 34:629-653):
//   - At modern Earth mantle potential temperature T_p = 1600 K, deep transition-zone + lower-mantle storage holds
//     c_deep(1600 K) = 200 ppm of bulk silicate mantle mass (~8.3e20 kg ~ 0.60 Earth oceans, squarely within
//     Hirschmann 2018's 0.55-0.95 OM present-day mantle water budget, within Bolfan-Casanova 2005's < 0.2 wt%
//     lower-mantle solubility bound, and below Dong et al. 2021's 2.29 OM total solid-mantle saturation median).
//   - Because OH- incorporation in nominally anhydrous mantle silicates is exothermic, storage capacity decreases with
//     mantle potential temperature by 2.29 -> 0.72 OM across +300 K (e-folding scale 260 K; Dong et al. 2021),
//     producing larger early oceans on hot Archean mantles and gradual ocean drawdown as the mantle cools, while
//     remaining bounded above by deepMantleWaterRetentionFraction * totalWater on desiccated planets.
inline constexpr double deepMantleReferenceWaterStorageMassFraction = 2.00e-4;
inline constexpr double deepMantleWaterStorageReferenceTemperatureKelvin = 1600.0;
inline constexpr double deepMantleWaterStorageTemperatureScaleKelvin = 260.0;
inline constexpr double deepMantleWaterStorageMinimumCoolingExponent = -0.5;
inline constexpr double deepMantleWaterStorageMaximumHeatingExponent = 6.0;

} // namespace derivean::simulation::columnAtmosphere
