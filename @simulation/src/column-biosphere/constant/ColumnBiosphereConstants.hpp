#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"

namespace derivean::simulation::columnBiosphere {

// Phototrophic liquid-ocean thermal stability window (Rothschild & Mancinelli 2001, Nature 409, 1092-1101;
// docs/credits.md): oxygenic cyanobacterial photosynthesis operates above polar seawater freezing (271.35 K) and cuts
// off cleanly at the 72 C (345.15 K) thermophilic upper ceiling.
inline constexpr double phototrophicColdLowerKelvin = 271.35;
inline constexpr double phototrophicColdUpperKelvin = 278.15;
inline constexpr double phototrophicHotLowerKelvin = 328.15;
inline constexpr double phototrophicHotUpperKelvin = 345.15;
inline constexpr double liquidOceanPresenceDepthMeters = 5.0;
inline constexpr double moltenCrustCutoffLiquidFraction = 0.05;
inline constexpr double oxidativeLandFreezingLowerKelvin = 255.15;
inline constexpr double oxidativeLandFreezingUpperKelvin = 275.15;
inline constexpr double hotCrustLandCutoffLowerKelvin = 550.0;
inline constexpr double hotCrustLandCutoffUpperKelvin = 620.0;

// Marine oxygenic organic carbon burial law (Lenton et al. 2018 COPSE Reloaded, Earth-Science Reviews 178; Bjerrum &
// Canfield 2002, Nature 417, 159-162; docs/credits.md): modern Earth organic carbon burial ~3.8e10 kg C/yr (~3.2 Tmol
// C/yr), Michaelis-Menten CO2 substrate half-saturation K_CO2 = 1.0 Pa, sub-linear silicate weathering phosphorus
// supply (exponent 0.45, bounded by hydrothermal/pelagic P recycling floor and riverine ceiling), anoxic Fe-oxide
// phosphate scavenging (~45% reduction) easing across ~500 Pa O2, and aerobic deep-ocean remineralization reducing
// burial efficiency at high O2 (Lenton et al. 2018).
inline constexpr double referenceMarineOrganicCarbonBurialRateKilogramsPerYear = 3.8e10;
inline constexpr double referenceHabitableSunlitOceanFraction = 0.55;
inline constexpr double carbonDioxidePhotosynthesisHalfSaturationPascals = 1.0;
inline constexpr double referenceContinentalWeatheringRateKilogramsPerYear =
    atmosphereState::continentalWeatheringReferenceRateKilogramsPerYear;
inline constexpr double weatheringNutrientSupplyExponent = 0.45;
inline constexpr double seafloorWeatheringPhosphorusBaseYield = 0.40;
inline constexpr double minimumMarinePhosphorusNutrientFactor = 0.65;
inline constexpr double maximumWeatheringNutrientFactor = 1.15;
inline constexpr double anoxicIronPhosphateScavengingReduction = 0.45;
inline constexpr double anoxicIronPhosphateScavengingTransitionPascals = 500.0;
inline constexpr double oxicMarineRemineralizationSensitivity = 0.85;

// Volcanic reduced gas + hydrothermal seafloor Fe2+/H2 serpentinization + early crustal Fe2+ titration (Claire, Catling
// & Zahnle 2006, Geobiology 4 Eq. 12; Catling & Kasting 2017 Ch. 10 Tables 10.1-10.2; docs/credits.md): magmatic
// reduced O2 sink (~4.0e-4 kg O2/kg basaltic magma) plus mantle-heat-flux-driven seafloor hydrothermal venting scaling
// as (q_basal / q_modern)^2.2 (q_modern = 0.087 W/m^2, modern hydrothermal sink ~1.35e10 kg O2/yr = 0.42 Tmol O2/yr)
// and primordial crustal Fe2+ / BIF oxidation buffer.
inline constexpr double volcanicOxygenDemandPerKilogramMagma = 4.0e-4;
inline constexpr double referenceModernBasalHeatFluxWattsPerSquareMeter = 0.087;
inline constexpr double referenceHydrothermalOxygenSinkRateKilogramsPerYear = 1.35e10;
inline constexpr double hydrothermalHeatFluxPowerExponent = 2.2;
inline constexpr double maximumHydrothermalHeatFluxScale = 40.0;
inline constexpr double initialCrustalFerrousTitrationRateKilogramsPerYear = 1.4e11;
inline constexpr double crustalFerrousTitrationCapacityKilograms = 5.0e18;

// Oxidative kerogen weathering & aerobic shelf remineralization negative feedback (Bolton, Berner & Petsch 2006, Am.
// J. Sci. 306; Daines, Mills & Lenton 2017, Nature Comm. 8; Lenton et al. 2018; docs/credits.md): sedimentary kerogen
// recycling rate constant k_ox = 1.85e-9 /yr (~540 Myr recycling timescale) with square-root pore-diffusion O2
// saturation anchored at 1 PAL (21,223 Pa) and a 35% marine-shelf/island-arc aerobic oxidation baseline alongside land.
inline constexpr double oxidativeKerogenWeatheringRateConstantPerYear = 1.85e-9;
inline constexpr double marineShelfOxidativeExposureBaseline = 0.35;
inline constexpr double oxidativeWeatheringReferenceLandFraction =
    atmosphereState::continentalWeatheringReferenceLandFraction;
inline constexpr double oxidativeWeatheringHalfSaturationOxygenPascals =
    atmosphereState::earthReferenceOxygenPartialPressurePascals;

// Oceanic subduction redox recycling (Plank & Manning 2019, Nature 574; docs/credits.md): only the pelagic oceanic
// fraction of buried organic carbon and oxidized seafloor basalt subducts and recombines to mantle CO2; cratonic
// continental kerogen and redbeds remain preserved on continents.
inline constexpr double oceanicSubductableRedoxFraction = 0.10;

// Scalar redox ODE substepping target (0.25 Myr << ~5-10 Myr atmospheric O2 residence time) guaranteeing non-negative
// reservoirs and step-size convergence across 1 Myr..200 Myr Deep-Time intervals.
inline constexpr double maximumBiosphereRedoxSubstepYears = 2.5e5;
inline constexpr unsigned maximumBiosphereRedoxSubsteps = 512U;

// Heimsath et al. (1997, Nature 388, 358-361; docs/credits.md) exponential pedogenic soil production law:
//   dh_soil/dt = P_0 * Phi_weather * (1 + gamma_bio * f_root(B)) * exp(-h_soil / h*) - k_denude(B) * h_soil.
inline constexpr double referenceSoilProductionRateMetersPerYear = 50.0e-6; // 50 m/Myr
inline constexpr double soilProductionDecayScaleDepthMeters = 0.6;
inline constexpr double soilRegolithDensityKilogramsPerCubicMeter =
    planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
inline constexpr double bioticSoilProductionAmplification = 2.5;
inline constexpr double bareSoilDenudationRatePerYear = 80.0e-6; // ~12.5 kyr bare regolith washout
inline constexpr double rootedSoilRetentionFactor = 5.5;         // roots extend residence time ~6.5x to ~81 kyr
inline constexpr double submergedSoilConversionRatePerYear = 1.0e-3;
inline constexpr double terrestrialSterilizationTemperatureKelvin = 600.0;

// Continuous terrestrial flora biomass & plant-trait laws (Pan et al. 2011; Erb et al. 2018; Monsi & Saeki 1953/2005;
// Cockell 2000; Belcher et al. 2010; Lenton & Watson 2000; Lenton et al. 2016; docs/credits.md).
inline constexpr double maximumTerrestrialBiomassCarbonDensityKilogramsPerSquareMeter = 22.0;
inline constexpr double maximumLeafAreaIndex = 6.5;
inline constexpr double leafAreaIndexBiomassScaleKilogramsPerSquareMeter = 2.2;
inline constexpr double canopyBeerLambertExtinctionCoefficient = 0.5;
inline constexpr double woodyTransitionLowerBiomassKilogramsPerSquareMeter = 1.2;
inline constexpr double woodyTransitionUpperBiomassKilogramsPerSquareMeter = 6.0;
inline constexpr double rootCohesionBiomassScaleKilogramsPerSquareMeter = 1.8;

inline constexpr double ultravioletShieldingLowerOzoneDobsonUnits = 100.0;
inline constexpr double ultravioletShieldingUpperOzoneDobsonUnits = 220.0;
inline constexpr double terrestrialFloraColdLowerTemperatureKelvin = 266.0;
inline constexpr double terrestrialFloraColdUpperTemperatureKelvin = 293.0;
inline constexpr double terrestrialFloraHotLowerTemperatureKelvin = 312.0;
inline constexpr double terrestrialFloraHotUpperTemperatureKelvin = 332.0;
inline constexpr double terrestrialCarbonDioxideHalfSaturationPascals = 8.0;
inline constexpr double pioneerBareRockSoilFactor = 0.04;
inline constexpr double soilHalfSaturationDepthMeters = 0.35;
inline constexpr double terrestrialBiomassTurnoverYears = 100.0;
inline constexpr double terrestrialDiebackTurnoverYears = 10.0;

// Belcher et al. (2010, PNAS 107, 22448-22453) / Lenton & Watson (2000) atmospheric oxygen wildfire suppression ramp
// above 17% O2, plus wet-mire peat burial fire modulation (Lenton et al. 2016, PNAS 113, 9704-9709) retaining a small
// waterlogged-peat refuge floor so Carboniferous-Permian coal burial stays active across 25-30% O2.
inline constexpr double wildfireLowerOxygenMoleFraction = 0.17;
inline constexpr double wildfireUpperOxygenMoleFraction = 0.32;
inline constexpr double wildfireMaximumMortalityFraction = 0.88;
inline constexpr double terrestrialPeatBurialFireOnsetOxygenMoleFraction = 0.17;
inline constexpr double terrestrialPeatBurialFireSuppressionOxygenMoleFraction = 0.32;
inline constexpr double terrestrialPeatBurialWetMireRefugeFloor = 0.15;

// Terrestrial net primary productivity and unrespired organic carbon burial fraction (Lenton et al. 2016, PNAS 113;
// Pan et al. 2011; docs/credits.md): ~99.88% heterotrophically respired, ~0.12% buried into sedimentary coal/peat.
inline constexpr double maximumTerrestrialNetPrimaryProductivityKilogramsPerSquareMeterPerYear = 1.0;
inline constexpr double terrestrialOrganicBurialFractionOfProductivity = 0.0012;

// GEOCARB biotic silicate weathering amplification (Schwartzman & Volk 1989; Berner 2004; docs/credits.md): bare
// abiotic continents weather at 0.25x modern vegetated Earth (4x biotic amplification).
inline constexpr double abioticContinentalWeatheringBaselineFraction = 0.25;
inline constexpr double continentalBioticWeatheringSaturationScale = 0.22;

// Stomatal evapotranspiration recycling over unfrozen vegetated land (van der Ent et al. 2010; Spracklen et al. 2012).
inline constexpr double maximumStomatalEvapotranspirationRecyclingFraction = 0.42;
inline constexpr double stomatalRecyclingFreezingLowerKelvin = 273.15;
inline constexpr double stomatalRecyclingWarmUpperKelvin = 290.0;

} // namespace derivean::simulation::columnBiosphere
