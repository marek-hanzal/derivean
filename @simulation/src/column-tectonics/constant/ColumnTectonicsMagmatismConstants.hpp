#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalSilicateEquationsOfState.hpp"

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Equilibrium mid-ocean ridge decompression basalt thickness on modern Earth (White, McKenzie & O'Nions 1992) and
// lifted physical Archean oceanic-crust cap (Herzberg, Condie & Korenaga 2010; Korenaga 2008: ~15-25 km at T_m ~ 1800 K
// while modern ~1600 K mantle yields ~6-7 km), gated strictly on active extensional divergence.
inline constexpr double equilibriumRidgeBasaltThicknessMeters = planetColumns::initialPrimordialBasaltThicknessMeters;
inline constexpr double maximumRidgeDecompressionBasaltThicknessMeters =
    planetColumns::maximumPrimordialBasaltThicknessMeters;
inline constexpr double ridgeDecompressionEmplacementTimescaleSeconds = 1.0e6 * chronology::secondsPerJulianYear;
inline constexpr double youngRidgeLithosphereThicknessMeters = planetColumns::initialPrimordialRidgeLidThicknessMeters;
// Extensional divergence rate velocity scale (2 mm/yr divided by local cell width sqrt(A_i) for exact mesh-resolution
// invariance across L2..L7) gating passive MORB ridge emplacement so static, converging, or solid-body-rotating plates
// never spontaneously grow oceanic crust.
inline constexpr double ridgeDivergenceGateVelocityMetersPerSecond = 0.002 / chronology::secondsPerJulianYear;

// Silicate mantle partial-melting latent heat Delta H_melt = 4.0e5 J/kg (Katz, Spiegelman & Langmuir 2003, Table 2:
// Delta S = 300 J/(kg*K) -> T*Delta S ~ 4.0e5 J/kg) drawn conservatively from residual mantle during melt extraction.
inline constexpr double silicateMantleMeltingLatentHeatJoulesPerKilogram = 4.0e5;

// Subduction recycling, gravity-scaled lower-crustal/mantle-lithosphere delamination (Kay & Kay 1993; Bird 1979;
// Houseman & Molnar 1997; Jull & Kelemen 2001), Katz et al. (2003) / Grove et al. (2006) hydrous sub-arc wedge
// melting, and Syracuse & Abers (2006) physical trench-to-arc distance (~100-250 km):
//   - intactInteriorCrustRecyclingMobility = 0.0 eliminates spontaneous basalt disappearance inside immobile plate
//     interiors; oceanic basalt recycles physically at convergent subduction edges or deep eclogitic roots.
//   - subductableOceanicVeneerThicknessLimitMeters = 2.5 km guards continental felsic crust from slab-load subduction.
//   - eclogiteDelaminationPressureThresholdPascals = 1.80 GPa (Ito & Kennedy 1971 plagioclase-out dense eclogite
//     crossover) scales eclogitization depth inversely with planetary gravity z_ecl = P_ecl/(rho*g).
inline constexpr double subductionRecyclingBasaltThresholdMeters = 9'000.0;
inline constexpr double lowerCrustEclogiteAnatexisBasaltThresholdMeters = 11'000.0;
inline constexpr double subductableOceanicVeneerThicknessLimitMeters = 2'500.0;
inline constexpr double subductableOceanicVeneerTransitionWidthMeters = 1'000.0;
// Accretionary terrane offscraping ceiling for stretched rifted continental margins and immature oceanic micro-arcs
// riding on negatively buoyant oceanic slabs (Cloos 1993; Oxburgh 1972; Cawood et al. 2009): dense mafic slab
// subducts beneath overriding plates while buoyant > 2.5 km felsic crust and depleted keel offscrape conservatively
// onto the overriding margin (zero deep-mantle felsic burial above 2.5 km; full collision block above 12 km).
inline constexpr double accretableStretchedCrustThicknessOnsetMeters = 8'000.0;
inline constexpr double accretableStretchedCrustThicknessLimitMeters = 12'000.0;
// Downgoing oceanic horst-and-graben subduction-channel sediment capacity (~500 m; Hilde 1983; von Huene & Scholl
// 1991; Clift & Vannucchi 2004): thin pelagic ooze (<= 500 m) is predominantly carried into the mantle, whereas thick
// (> 1 km) trench turbidite aprons and immature island arcs are predominantly offscraped onto an overriding
// continental backstop (full offscraping above 10 km overriding felsic crust).
inline constexpr double subductionChannelSedimentCapacityMeters = 500.0;
inline constexpr double fullContinentalBackstopOffscrapeFelsicThicknessMeters = 10'000.0;
// Gabbro -> garnet-granulite -> dense eclogite density crossover (Ito & Kennedy 1971, AGU Monogr. 14:303-314; Jull &
// Kelemen 2001, JGR 106(B4):6423-6446): mafic lower crust crosses mantle peridotite density at the plagioclase-out
// eclogite boundary (~1.80-1.95 GPa, ~60-65 km crustal depth on Earth, matching docs/credits.md 1.85 GPa at 1,000 K)
// and requires Moho temperatures above the cold cratonic shield floor (> 673-773 K) for Rayleigh-Taylor convective
// instability on geological timescales, keeping 35-53 km Archean cratons stable.
inline constexpr double eclogiteDelaminationPressureThresholdPascals = 1.85e9;
inline constexpr double eclogiteDelaminationPressureRampPascals = 0.15e9;
inline constexpr double eclogiteDelaminationMinimumMohoTemperatureKelvin = 673.15;
inline constexpr double eclogiteDelaminationFullMohoTemperatureKelvin = 773.15;
inline constexpr double eclogiteDelaminationNonlinearExcessScaleMeters = 15'000.0;
inline constexpr double minimumDelaminatedSubMohoLidMeters = 5'000.0;
inline constexpr double subductionRecyclingTimescaleSeconds = 4.0e6 * chronology::secondsPerJulianYear;
// Reymer & Schubert (1984, Tectonics 3:63-77) and Stern (2002): global magmatic arc crustal addition (~2.5-3.5 km^3/yr)
// represents ~12-18% of subducted oceanic basalt flux (~21 km^3/yr) at mature Cordilleran MASH margins.
inline constexpr double primaryArcMeltToFelsicEfficiency = 0.95;
inline constexpr double maximumSubductionArcFelsicConversionFraction = 0.20;
// Pressure-controlled overriding-crust magmatic arc differentiation (Jagoutz & Schmidt 2013, EPSL 371-372:177-190,
// DOI 10.1016/j.epsl.2013.03.051; Kelemen & Behn 2016, Nature Geoscience 9:197-205, DOI 10.1038/ngeo2662; Alonso-Perez,
// Muntener & Ulmer 2009, CMP 157:541-558, DOI 10.1007/s00410-008-0351-8; Chiaradia 2015, Sci. Rep. 5:8115; Farner &
// Lee 2017, EPSL 470:96-107; Annen, Blundy & Sparks 2006, J. Petrol. 47:505-539; Hildreth & Moorbath 1988, CMP 98):
//   - Low-pressure intra-oceanic island arcs (P_Moho <= 0.40 GPa, < ~14 km crust on Earth) lose ~67-70% of primary
//     mantle-derived hydrous basaltic melt as dense lower-arc mafic/ultramafic cumulates, retaining ~33% net buoyant
//     intermediate/felsic differentiate (Kohistan arc: 30% mass balance in Jagoutz & Schmidt 2013; 29% plutons / 36%
//     lavas buoyant in Kelemen & Behn 2016).
//   - Across the amphibole-to-garnet deep crustal hot-zone pressure transition [0.40, 0.80] GPa (~14-28 km crust on
//     Earth, scaling automatically with planetary gravity), high-pressure hydrous fractionation and lower-crustal
//     anatexis raise buoyant felsic yield smoothly to 100% of the Reymer & Schubert (1984) / Stern (2002) mature
//     continental-arc addition budget.
inline constexpr double lowPressureBuoyantArcDifferentiateFraction = 0.33;
inline constexpr double mohoArcDifferentiationOnsetPressurePascals = 0.40e9;
inline constexpr double mohoArcDifferentiationFullPressurePascals = 0.80e9;
// Pre-existing fertile felsic crustal mass fraction required alongside deep-crustal Moho pressure (0.40-0.80 GPa) to
// sustain an Annen et al. (2006) / Hildreth & Moorbath (1988) continental Deep Crustal Hot Zone (MASH) assimilation
// regime; thick pure-mafic intra-oceanic arcs (such as 30-40 km Kohistan, Jagoutz & Schmidt 2013; or 25 km Archean
// basaltic seafloor) carry zero fertile felsic crust and remain at the 0.33 buoyant intra-oceanic differentiate yield.
inline constexpr double overridingCrustFertileFelsicOnsetMassFraction = 0.02;
inline constexpr double overridingCrustFertileFelsicFullMassFraction = 0.15;
inline constexpr double subductionWedgeMeltingPressurePascals = 2.5e9;
inline constexpr double referenceSubductionWedgeWaterWeightPercent = 0.80;
inline constexpr double trenchToArcMinimumDistanceMeters = 100'000.0;
inline constexpr double trenchToArcPreferredDistanceMeters = 175'000.0;
inline constexpr double trenchToArcDistanceSpreadMeters = 60'000.0;
inline constexpr double trenchToArcMaximumDistanceMeters = 300'000.0;
// Total-crust hydrostatic magmatic neutral-buoyancy ceilings (Christensen & Mooney 1995, JGR 100(B6):9761-9788:
// 39.2 km global continental mean, 41.5 km shields; Stern 2002 Sec. 6; Profeta et al. 2015 Fig. 1; Ryan 1987):
// transitions smoothly from 27.5 km total crust (~20.5 km felsic over 7 km MORB) for unconfined intra-oceanic arcs to
// 39.5 km total crust (~32.5 km felsic over 7 km mafic lower crust) for mature continental-margin arcs while keeping
// deep eclogitic orogen roots bounded by Moho delamination (~55-65 km).
inline constexpr double unconfinedMagmaticTotalCrustCeilingMeters = 27'500.0;
inline constexpr double confinedMagmaticTotalCrustCeilingMeters = 39'500.0;
inline constexpr double unconfinedMagmaticFelsicCeilingMeters =
    unconfinedMagmaticTotalCrustCeilingMeters - equilibriumRidgeBasaltThicknessMeters;
inline constexpr double confinedMagmaticFelsicCeilingMeters =
    confinedMagmaticTotalCrustCeilingMeters - equilibriumRidgeBasaltThicknessMeters;
inline constexpr double intactInteriorCrustRecyclingMobility = 0.0;
inline constexpr double recyclingBoundaryDamageScale = 0.25;
inline constexpr double deepMohoEclogiteTotalCrustThresholdMeters = 24'000.0;
inline constexpr double deepMohoEclogiteTotalCrustRampMeters = 10'000.0;
inline constexpr double mohoEclogiteRecyclingOnsetPressurePascals = 0.90e9;

// Anhydrous peridotite adiabatic decompression melting beneath buoyant mantle upwellings and thinned rifts (White &
// McKenzie 1995; McKenzie & Bickle 1988; Katz, Spiegelman & Langmuir 2003; Stolper et al. 1981 3.5 GPa neutral
// buoyancy; Detrick & Crough 1978; Watts 2001).
inline constexpr double decompressionMeltMaximumPressurePascals =
    planetColumns::decompressionMeltMaximumPressurePascals;
inline constexpr double maximumMantleBasaltMeltFertilityFraction =
    planetColumns::maximumMantleBasaltMeltFertilityFraction;
inline constexpr double maximumDecompressionMeltExcessThicknessMeters = 35'000.0;
inline constexpr double decompressionMeltEmplacementTimescaleSeconds = 15.0e6 * chronology::secondsPerJulianYear;
inline constexpr double decompressionMeltUnderplateFraction = 0.35;
// Global mean extrusive volcanic partition (~15%, ~5:1 intrusive:extrusive ratio; White, Crisp & Spera 2006, G-Cubed
// 7:Q03010), shared identically by volcanic edifice height accumulation and surface stratigraphy emplacement.
inline constexpr double decompressionMeltExtrusiveEdificeFraction = 0.15;
inline constexpr double subductionArcExtrusiveEdificeFraction = 0.15;
inline constexpr double decompressionMeltLithosphereThinningFloorMeters = 25'000.0;
inline constexpr double decompressionMeltLithosphereRejuvenationScaleMeters = 20'000.0;
// Refractory dry Archean harzburgite cratonic keels resist small magma additions and erode significantly only under
// sustained mantle plume head / LIP melting (Lee, Luffi & Chin 2011; Foley 2008).
inline constexpr double decompressionMeltKeelRejuvenationScaleMeters = 150'000.0;
inline constexpr double decompressionAmbientReferenceFelsicScaleMeters = 5'000.0;
inline constexpr double decompressionMeltAmbientScatterBandKelvin = 25.0;

// Physical Archean tonalite-trondhjemite-granodiorite (TTG) differentiation by partial melting of thickened hydrated
// basaltic oceanic plateaus / volcanic roots (Moyen & Martin 2012, Lithos 148:312-336; Rapp & Watson 1995, J. Petrol.
// 36:891-931; Bedard 2006, GCA 70(5):1188-1214; Dhuime et al. 2012, Science 335:1334-1336; Herzberg, Condie & Korenaga
// 2010): draws mass strictly from thickened basalt (30% TTG felsic + 70% dense garnet-amphibolite/eclogitic restite
// returning to mantle), localized strictly to hot Archean mantle plume cores (T_m in [1885, 1920] K and >= max(4.5 K,
// min(1.75 * sigma_Tm, 52 K)) above mean mantle; Farnetani 1997; Dalton et al. 2014; Herzberg et al. 2010) or deep
// garnet-amphibolite mafic sagduction roots (1.05-1.35 GPa, ~36-46 km basalt; Rapp & Watson 1995 >= 1.0 GPa), keeping
// ambient Archean oceanic seafloor cleanly mafic while nucleating discrete cratons that undergo full Wilson cycles.
inline constexpr double archeanTtgMinimumMantleTemperatureKelvin = 1885.0;
inline constexpr double archeanTtgTemperatureRampKelvin = 35.0;
inline constexpr double archeanTtgPlumeExcessThresholdKelvin = 52.0;
inline constexpr double archeanTtgPlumeExcessRampKelvin = 28.0;
inline constexpr double archeanTtgMinimumPlumeExcessFloorKelvin = 4.5;
inline constexpr double archeanTtgPlumeStandardDeviationMultiplier = 1.75;
inline constexpr double archeanTtgMinimumBasaltThicknessMeters = 12'000.0;
inline constexpr double archeanTtgFullBasaltThicknessMeters = 18'000.0;
inline constexpr double archeanTtgMinimumMohoPressurePascals = 0.45e9;
inline constexpr double archeanTtgFullMohoPressurePascals = 0.90e9;
inline constexpr double archeanTtgDeepRootMinimumPressurePascals = 1.05e9;
inline constexpr double archeanTtgDeepRootFullPressurePascals = 1.35e9;
inline constexpr double archeanTtgTargetThicknessMeters = 34'000.0;
inline constexpr double archeanTtgDifferentiationTimescaleSeconds = 75.0e6 * chronology::secondsPerJulianYear;

// Hydrous/thermal overriding back-arc weakening belt (~150-350 km behind active subduction trenches; Hyndman, Currie &
// Mazzotti 2005; Currie & Hyndman 2006): propagates softening across continent-continent edges behind trenches so
// Andean-style cordilleran shortening localizes naturally.
inline constexpr double backArcWeakeningInnerDistanceMeters = 180'000.0;
inline constexpr double backArcWeakeningOuterDistanceMeters = 350'000.0;
inline constexpr double backArcHydrousYieldReductionFraction = 0.25;

// Explicit parabolic stability CFL bound for Bird (1991) lower-crustal diffusion (dt * (D_lc / A_i) * sum(L_e / d_e)
// <= 0.40, i.e. dt <= ~0.10 * dx^2 / D_lc on hexagonal Voronoi meshes), paired with the non-inverting edge monotonicity
// cap so extreme hot Archean diffusivities never stall integration with > 16 diffusion-only substeps.
inline constexpr double lowerCrustDiffusionCflNumber = 0.40;
inline constexpr std::uint32_t maximumLowerCrustDiffusionSubsteps = 16U;

} // namespace derivean::simulation::columnTectonics
