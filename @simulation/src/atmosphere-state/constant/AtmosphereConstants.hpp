#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

namespace derivean::simulation::atmosphereState {

// Exact SI 2019 defining constants and standard atmospheric pressure (BIPM 2019; CODATA 2022; docs/credits.md).
inline constexpr double standardAtmospherePascals = 101'325.0;
inline constexpr double avogadroConstantPerMole = 6.02214076e23;
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin =
    material::cosmicMicrowaveBackgroundTemperatureKelvin;

// Molar masses [kg/mol] (IUPAC CIAAW standard atomic weights; docs/credits.md).
inline constexpr double waterMolarMassKilogramsPerMole = 0.01801528;
inline constexpr double carbonDioxideMolarMassKilogramsPerMole = 0.0440095;
inline constexpr double nitrogenMolarMassKilogramsPerMole = 0.0280134;
inline constexpr double oxygenMolarMassKilogramsPerMole = 0.0319988;
inline constexpr double elementalCarbonMolarMassKilogramsPerMole =
    carbonDioxideMolarMassKilogramsPerMole - oxygenMolarMassKilogramsPerMole;
inline constexpr double carbonMassFractionOfCarbonDioxide =
    elementalCarbonMolarMassKilogramsPerMole / carbonDioxideMolarMassKilogramsPerMole;
inline constexpr double oxygenMassFractionOfCarbonDioxide =
    oxygenMolarMassKilogramsPerMole / carbonDioxideMolarMassKilogramsPerMole;
// Stoichiometric calcite CaCO3 = CaO + CO2 molar masses [kg/mol] (IUPAC CIAAW; Morse & Mackenzie 1990).
inline constexpr double calciumCarbonateMolarMassKilogramsPerMole = 0.1000869;
inline constexpr double calciumOxideMolarMassKilogramsPerMole =
    calciumCarbonateMolarMassKilogramsPerMole - carbonDioxideMolarMassKilogramsPerMole;
inline constexpr double stoichiometricCarbonateMassPerCarbonDioxideMass =
    calciumCarbonateMolarMassKilogramsPerMole / carbonDioxideMolarMassKilogramsPerMole;
inline constexpr double stoichiometricCarbonateCationMassPerCarbonDioxideMass =
    calciumOxideMolarMassKilogramsPerMole / carbonDioxideMolarMassKilogramsPerMole;
inline constexpr double earthReferenceOxygenPartialPressurePascals = 21'223.0;
// Congruent SiO2 vapor equivalent (60.0843 g/mol) paired with the Stewart et al. (2019) M-ANEOS forsterite Kirchhoff
// saturation curve below; partially dissociated magma-ocean rock vapors (SiO + Mg + O2) have a lower mean molar mass
// (~38-44 g/mol, Fegley & Schaefer 2012), which shifts scale height by ~1.4x while preserving the exact M-ANEOS
// equilibrium saturation vapor pressure anchors.
inline constexpr double silicateVaporMolarMassKilogramsPerMole = 0.0600843;
inline constexpr double earthReferenceAirMolarMassKilogramsPerMole = 0.0289647;

// Specific heat capacities at constant pressure [J/(kg*K)] (NIST-JANAF / IAPWS-95; docs/credits.md).
inline constexpr double waterVaporSpecificHeatJoulesPerKilogramKelvin = 1996.0;
inline constexpr double carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin = 846.0;
inline constexpr double nitrogenGasSpecificHeatJoulesPerKilogramKelvin = 1040.0;
inline constexpr double oxygenGasSpecificHeatJoulesPerKilogramKelvin = 918.0;
inline constexpr double crustalOxidizedOxygenSpecificHeatJoulesPerKilogramKelvin = 900.0;
inline constexpr double organicCarbonSpecificHeatJoulesPerKilogramKelvin = 1200.0;
inline constexpr double silicateVaporSpecificHeatJoulesPerKilogramKelvin = 1150.0;
inline constexpr double crustalCarbonateSpecificHeatJoulesPerKilogramKelvin = 900.0;
// Halite NaCl specific heat capacity at 298.15 K (NIST-JANAF: 50.50 J/(mol*K) / 0.0584428 kg/mol ~ 864 J/(kg*K)).
inline constexpr double evaporiteSaltSpecificHeatJoulesPerKilogramKelvin = 864.0;
inline constexpr double dissolvedSilicaSpecificHeatJoulesPerKilogramKelvin = 900.0;
inline constexpr double mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin = 1260.0;
// Small endothermic enthalpy of H2O exsolution from hydrous silicate melt (OH- -> supercritical H2O vapor; Silver &
// Stolper 1989; Zhang 1999) when mantle dissolved water shares the exact same enthalpy zero-point datum as atmospheric
// water vapor and condensed water.
inline constexpr double mantleWaterExsolutionEnthalpyJoulesPerKilogram = 2.0e5;

// Water triple, critical point, and Ice Ih fusion constants (Wagner & Pruss 2002, IAPWS-95; Feistel & Wagner 2006;
// docs/credits.md).
inline constexpr double waterTriplePointTemperatureKelvin = 273.16;
inline constexpr double waterTriplePointPressurePascals = 611.657;
inline constexpr double waterBoilingPointTemperatureKelvin = 373.15;
inline constexpr double waterCriticalPointTemperatureKelvin = 647.096;
inline constexpr double waterCriticalPointPressurePascals = 22.064e6;
inline constexpr double waterLatentHeatAtBoilingJoulesPerKilogram = 2.2564e6;
inline constexpr double waterLatentHeatOfFusionJoulesPerKilogram = 333'550.0;
// Continuous positive-heat-capacity water enthalpy spine & regularized Watson (1943) latent heat anchored to
// NIST/IAPWS-95 saturation tables (Wagner & Pruss 2002):
//   L_v(T) = L_v(373.15 K) * ((u + eps)^0.38 - eps^0.38) / ((1 + eps)^0.38 - eps^0.38),  u = (T_c - T)/(T_c - 373.15)
//   h_vap(T)  = h_0 + c_p,vap * T  (strictly positive dh_vap/dT = +1996 J/(kg*K) everywhere)
//   h_cond(T) = h_vap(T) - L_v(T)  (strictly positive dh_cond/dT everywhere, bounded near T_c without a 98 kJ/(kg*K)
//                                   spike, and exact 0 J/kg phase jump at T_c = 647.096 K)
inline constexpr double waterVaporEnthalpyZeroOffsetJoulesPerKilogram = 3.45e6;
inline constexpr double waterWatsonLatentHeatExponent = 0.38;
inline constexpr double waterWatsonRegularizationOffset = 0.03;

// Three-parameter Kirchhoff-Clausius-Clapeyron silicate saturation law anchored to Stewart et al. (2019) M-ANEOS
// forsterite liquid-vapor table (ANEOS.OUTPUT v1.0.0: 2389.37 K -> 55.3708 Pa, 3375.69 K -> 100.000 kPa [1 bar],
// 4491.35 K -> 5.30295 MPa; verified <= 5.1% across all held-out rows in 2350..4600 K, including 3973.94 K ->
// 1.1313 MPa). Valid for congruent Mg2SiO4 liquid-vapor coexistence in [2200, 4600] K; reacting basalt/peridotite
// magma vapors (SiO + Mg + O2) can differ by a factor of ~2-3 outside pure forsterite (Melosh 2007; Zahnle et al.
// 2007; docs/credits.md).
inline constexpr double silicateVaporKirchhoffIntercept = 92.2261173065;
inline constexpr double silicateVaporKirchhoffSlopeKelvin = 81'046.901382;
inline constexpr double silicateVaporKirchhoffLogTerm = -6.9795329540;
inline constexpr double silicateVaporLatentHeatJoulesPerKilogram = 8.96e6;
inline constexpr double silicateVaporReferenceTemperatureKelvin = 2500.0;
inline constexpr double maximumSilicateVaporCrustMassFraction = 0.50;

// Bulk terrestrial accessible volatile mass fractions relative to planetary silicate mass (Marty 2012 EPSL 313-314;
// Hirschmann 2018; Zahnle et al. 2007; Sleep & Zahnle 2001; Marty et al. 2013; docs/credits.md).
// Earth silicate mass ~4.18e24 kg -> ~2.30e21 kg H2O (~1.64 Earth oceans), ~4.60e20 kg CO2 (~88 bar total budget),
// ~5.85e18 kg N2 (~1.12 bar total budget).
inline constexpr double earthReferenceWaterMassFractionOfSilicate = 5.50e-4;
inline constexpr double earthReferenceCarbonDioxideMassFractionOfSilicate = 1.10e-4;
inline constexpr double earthReferenceNitrogenMassFractionOfSilicate = 1.40e-6;
// Bulk accessible terrestrial evaporite/oceanic salt mass fraction relative to planetary silicate mass (Hay et al.
// 2006, Palaeogeogr. Palaeoclimatol. Palaeoecol. 240:3-46; Millero et al. 2008, Deep-Sea Res. I 55:50-72, Reference
// Salinity S_R = 35.16504 g/kg): ~7.5e19 kg total salt (~5.6e19 kg initial dissolved surface ocean salt + 25% deep
// mantle/recycled salt reserve).
inline constexpr double earthReferenceEvaporiteSaltMassFractionOfSilicate = 1.80e-5;
inline constexpr double earthReferenceOceanMassKilograms = 1.40e21;
inline constexpr double earthReferenceSeawaterSalinityMassFraction = 0.03516504;

// Deep-mantle solid/interstitial retention floors during magma-ocean crystallization (Elkins-Tanton 2008;
// Hirschmann et al. 2009): volatiles locked below the crystallizing upper magma ocean feed secular volcanic outgassing.
inline constexpr double deepMantleWaterRetentionFraction = 0.36;
inline constexpr double deepMantleCarbonDioxideRetentionFraction = 0.25;
inline constexpr double deepMantleNitrogenRetentionFraction = 0.16;
inline constexpr double deepMantleSaltRetentionFraction = 0.25;

// Magma-ocean silicate-melt volatile solubility laws (Dixon et al. 1995; Pan et al. 1991; Libourel et al. 2003;
// Elkins-Tanton 2008; Bower et al. 2019; docs/credits.md):
//   X_H2O(P) = waterMeltSolubilityPerRootPascal * sqrt(P)   [Sieverts' law for OH- in basaltic/peridotitic melt]
//   X_CO2(P) = carbonDioxideMeltSolubilityPerPascal * P     [Henry's law]
//   X_N2(P)  = nitrogenMeltSolubilityPerPascal * P          [Henry's law, oxidized magma ocean]
inline constexpr double waterMeltSolubilityPerRootPascal = 3.0e-6;
inline constexpr double carbonDioxideMeltSolubilityPerPascal = 5.5e-12;
inline constexpr double nitrogenMeltSolubilityPerPascal = 7.0e-13;
inline constexpr double maximumEquilibratingMagmaOceanMantleFraction = 0.45;

// Semi-gray radiative-convective greenhouse & shortwave Rayleigh transfer constants (Lacis & Hansen 1974; Abe & Matsui
// 1985; Nakajima, Hayashi & Abe 1992; Myhre et al. 1998; Halevy et al. 2009; Wordsworth et al. 2010; Pierrehumbert
// 2010; Robinson & Catling 2012; Shine, Ptashnik & Radel 2012; Goldblatt et al. 2013; Kopparapu et al. 2013;
// docs/credits.md).
inline constexpr double atmosphericPhotosphereReferenceEmissivity = 0.94;
inline constexpr double waterVaporLogarithmicBandStrength = 0.43;
inline constexpr double waterVaporLogarithmicReferencePressurePascals = 95.0;
inline constexpr double waterVaporSelfContinuumOpacitySquareMetersPerKilogram = 0.010;
inline constexpr double waterVaporDimerContinuumRollOffTemperatureKelvin = 600.0;
inline constexpr double carbonDioxideContinuumOpacitySquareMetersPerKilogram = 8.5e-6;
inline constexpr double carbonDioxideHotBandThermalExponent = 1.3;
inline constexpr double carbonDioxideLogarithmicBandStrength = 0.072;
inline constexpr double carbonDioxideLogarithmicReferencePressurePascals = 3.0;
inline constexpr double carbonDioxideStratosphericColumnFraction = 1.0e-3;
// Reduced effective CO2 15-um band strength above an optically thick H2O steam photosphere due to H2O rotational-band
// overlap (Marcq 2012 Fig. 3; Lebrun et al. 2013 Fig. 3: 60 bar CO2 lowers 282 W/m^2 steam limit to ~250 W/m^2).
inline constexpr double stratosphericCarbonDioxideBandStrength = 0.025;
inline constexpr double nitrogenCollisionInducedOpacitySquareMetersPerKilogram = 1.2e-6;
inline constexpr double silicateVaporGrayInfraredOpacitySquareMetersPerKilogram = 0.0030;
inline constexpr double nearInfraredWindowTransitionTemperatureKelvin = 2200.0;
inline constexpr double simpsonNakajimaReferenceOutgoingLongwaveRadiationWattsPerSquareMeter = 282.0;
inline constexpr double simpsonNakajimaContinuumReferenceOpticalDepth = 0.055;
inline constexpr double simpsonNakajimaPowerMeanExponent = 14.0;
inline constexpr double stratosphericTriatomicAdiabaticExponent = 0.45;
inline constexpr double earthReferenceSurfaceGravityMetersPerSecondSquared = 9.80665;
inline constexpr double earthReferenceRayleighOpticalDepthAtFiveHundredNanometers = 0.145;

// Carbonate-silicate weathering and volcanic/subduction carbon cycle constants (Walker, Hays & Kasting 1981;
// Sleep & Zahnle 2001; West et al. 2005; Dasgupta & Hirschmann 2010; Foley 2015; Krissansen-Totton et al. 2018;
// Plank & Manning 2019; Marty & Tolstikhin 1998; docs/credits.md).
inline constexpr double earthReferenceSurfaceAreaSquareMeters = 5.100656e14;
inline constexpr double weatheringReferenceCarbonDioxidePressurePascals = 33.0;
inline constexpr double weatheringReferenceTemperatureKelvin = 288.0;
inline constexpr double continentalWeatheringReferenceRateKilogramsPerYear = 2.6e11;
inline constexpr double seafloorWeatheringReferenceRateKilogramsPerYear = 0.7e11;
inline constexpr double continentalWeatheringPressureExponent = 0.30;
inline constexpr double seafloorWeatheringPressureExponent = 0.23;
inline constexpr double continentalWeatheringTemperatureScaleKelvin = 13.7;
inline constexpr double seafloorWeatheringTemperatureScaleKelvin = 25.0;
inline constexpr double continentalWeatheringFreezingLowerKelvin = 273.15;
inline constexpr double continentalWeatheringFreezingUpperKelvin = 283.15;
inline constexpr double seafloorWeatheringFreezingLowerKelvin = 271.35;
inline constexpr double seafloorWeatheringFreezingUpperKelvin = 281.35;
inline constexpr double continentalWeatheringReferenceLandFraction = 0.30;
inline constexpr double supplyLimitedWeatheringMaximumMultiple = 24.0;
inline constexpr double referenceVolcanicMeltFraction = 0.08;
// Incipient carbonatite mantle melt extraction fraction (~1.5% melt; Dasgupta & Hirschmann 2010 EPSL 298) giving
// ~55x incompatible CO2 enrichment in primary mantle melts to match ~6-8 Tmol/yr Earth volcanic CO2 outgassing.
inline constexpr double carbonDioxideIncipientMeltFraction = 0.015;
inline constexpr double volcanicWaterDegassingFraction = 0.65;
inline constexpr double volcanicCarbonDioxideDegassingFraction = 0.85;
inline constexpr double volcanicNitrogenDegassingFraction = 0.80;
inline constexpr double volcanicSaltDegassingFraction = 0.35;
inline constexpr double subductionCarbonateArcDecarbonationFraction = 0.45;
// Only the altered-oceanic-crust / pelagic seafloor portion (~25% of oceanic crust share) is subducted; continental
// platform/shelf limestones remain preserved on cratons (Plank & Manning 2019 Nature 574).
inline constexpr double oceanicSubductableCarbonateFraction = 0.25;
inline constexpr double carbonateThermalDecarbonationTemperatureKelvin = 950.0;

// Chondritic bolide volatile delivery fractions (Alexander et al. 2012 Science 337; Marty 2012; docs/credits.md):
// applied strictly to silicate/chondritic projectiles (metallic iron bolides carry 0% volatiles).
inline constexpr double chondriticBolideWaterMassFraction = 0.010;
inline constexpr double chondriticBolideCarbonDioxideMassFraction = 0.0025;
inline constexpr double chondriticBolideNitrogenMassFraction = 0.00008;

// Atmospheric space escape constants (Watson, Donahue & Walker 1981; Ribas et al. 2005 ApJ 622; Catling & Zahnle 2009;
// Catling & Kasting 2017 Table 5.1; Shuvalov 2009 MAPS 44; Schlichting, Sari & Yalinewich 2015 Icarus 247).
inline constexpr double modernSolarExtremeUltravioletFluxAtOneAstronomicalUnitWattsPerSquareMeter = 4.64e-3;
inline constexpr double extremeUltravioletSaturationAgeSeconds = 100.0e6 * chronology::secondsPerJulianYear;
inline constexpr double extremeUltravioletEscapeEfficiencyFactor = 0.15;
inline constexpr double extremeUltravioletEvolutionPowerLawExponent = 1.23;
inline constexpr double nominalExobaseTemperatureKelvin = 1000.0;
inline constexpr double nominalAtmosphericCollisionCrossSectionSquareMeters = 3.0e-19;
inline constexpr double coldTrapReferenceTemperatureKelvin = 330.0;

// Molecular Rayleigh scattering cross-section ratios relative to N2 at 532 nm:
// - N2 (1.00), O2 (0.85), and CO2 (2.50): measured directly in Sneep & Ubachs (2005) JQSRT 92 Table 2
// (docs/credits.md).
// - H2O (0.72): derived from refractive-index scaling ((n_H2O - 1)/(n_N2 - 1))^2 using IAPWS steam refractivity
//   (Harvey, Gallagher & Levelt Sengers 1998 J. Phys. Chem. Ref. Data 27; King factor ~1.001).
// - Silicate vapor (3.20): high-temperature SiO/MgO polarizability estimate (~+/-50% uncertainty; no direct visible
//   laboratory Rayleigh cross-section measurements exist at 2500..4500 K).
inline constexpr double nitrogenRelativeRayleighCrossSection = 1.00;
inline constexpr double oxygenRelativeRayleighCrossSection = 0.85;
inline constexpr double carbonDioxideRelativeRayleighCrossSection = 2.50;
inline constexpr double waterVaporRelativeRayleighCrossSection = 0.72;
inline constexpr double silicateVaporRelativeRayleighCrossSection = 3.20;

} // namespace derivean::simulation::atmosphereState
