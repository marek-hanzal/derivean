#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustEvolution {

// Oceanic crust creation, lithosphere thermal aging, slab pull, subduction arc differentiation,
// continental collision orogeny, hotspot volcanism, and exact silicate mass conservation constants.
// Measured / literature physical parameters (Section 1) and DeRivean continuum-closure parameters
// (Section 2) are separated explicitly. Full bibliography is maintained in docs/credits.md.

// --- 1. Measured & Literature Planetary Crustal Parameters ---

// Representative crustal bulk densities (Turcotte & Schubert 2014 Ch. 4; White, McKenzie & O'Nions 1992;
// Christensen & Mooney 1995; Rudnick & Gao 2003; Green & Ringwood 1967; Cloos 1993):
// - Oceanic basaltic crust: ~2,950 kg/m^3 (literature 2,900-3,000 kg/m^3)
// - Subducted/delaminated eclogite (gabbro -> eclogite above ~1.5 GPa): ~3,500 kg/m^3
// - Bulk felsic/granitic continental crust: ~2,700 kg/m^3 (upper granitic ~2,670, bulk ~2,700-2,800 kg/m^3)
// - Compacted marine/terrestrial sediment column: ~2,400 kg/m^3
inline constexpr double oceanicBasaltDensityKilogramsPerCubicMeter = 2'950.0;
inline constexpr double subductedEclogiteDensityKilogramsPerCubicMeter = 3'500.0;
inline constexpr double continentalFelsicDensityKilogramsPerCubicMeter = 2'700.0;
inline constexpr double sedimentDensityKilogramsPerCubicMeter = 2'400.0;

// Effective crustal thermal conductivities (Stein & Stein 1992 GDH1; Clauser & Huenges 1995; Turcotte & Schubert 2014
// Ch. 4; Jaupart & Mareschal 2014):
// - Oceanic basaltic plate crust: 3.0 W/(m*K) effective (Stein & Stein 1992 GDH1 oceanic plate k = 3.138 W/(m*K)
//   accounting for shallow ridge/flank hydrothermal circulation alongside gabbro/basalt conduction).
// - Bulk felsic/granitic continental crust: 2.5 W/(m*K) (Clauser & Huenges 1995; Jaupart & Mareschal 2014).
// - Compacted sediment column: 1.8 W/(m*K).
inline constexpr double oceanicBasaltThermalConductivityWattsPerMeterKelvin = 3.0;
inline constexpr double continentalFelsicThermalConductivityWattsPerMeterKelvin = 2.5;
inline constexpr double sedimentThermalConductivityWattsPerMeterKelvin = 1.8;

// Incompatible Heat-Producing Element (U, Th, K) partitioning between Bulk Silicate Earth (BSE) mantle and crust
// (McDonough & Sun 1995; Rudnick & Gao 2003; Workman & Hart 2005; Arevalo & McDonough 2010; Dye 2012):
// - Partial melting into MORB/OIB basalt enriches U/Th/K ~3x over moderately depleted upper mantle (~0.1-0.2 TW
//   globally; Arevalo & McDonough 2010; Workman & Hart 2005).
// - Intracrustal differentiation concentrates U/Th/K in upper/middle granitic crust while leaving dense lower-crustal
//   granulite roots strongly depleted (Rudnick & Gao 2003 Table 12: lower continental crust heat production ~0.19
//   uW/m^3 vs bulk ~0.79 uW/m^3 -> 0.24x bulk continental layer).
inline constexpr double basaltMeltingRadiogenicEnrichmentFactor = 3.0;
inline constexpr double deepLowerCrustDelaminationRadiogenicRetentionFraction = 0.24;

// Modern sub-ridge ambient MORB potential temperature (~1,350 C = 1,623 K, Herzberg et al. 2007) and normal modern
// oceanic crust thickness (~7.0 km; White, McKenzie & O'Nions 1992: 7.1 +/- 0.8 km).
inline constexpr double modernMidOceanRidgePotentialTemperatureKelvin = 1'623.0;
inline constexpr double modernMidOceanRidgeCrustThicknessMeters = 7'000.0;

// Oceanic thermal plate cooling model (Parsons & Sclater 1977; Stein & Stein 1992 GDH1; Turcotte & Schubert 2014
// Ch. 4): half-space thickening factor 2.32 * sqrt(kappa * t) with kappa = 1e-6 m^2/s and asymptotic plate
// thickness ~95 km at old oceanic ages.
inline constexpr double oceanicPlateAsymptoticThermalThicknessMeters = 95'000.0;
inline constexpr double oceanicLithosphereThermalDiffusivitySquareMetersPerSecond = 1.0e-6;
inline constexpr double halfSpaceCoolingThicknessFactor = 2.32;

// Upper-mantle transition depth setting the vertical length of a subducting slab (~670 km, PREM / Dziewonski &
// Anderson 1981; Turcotte & Schubert 2014 Ch. 6 §6.22).
inline constexpr double upperMantleSlabPullDepthMeters = 670'000.0;

// Dry peridotite solidus pressure dependence across 0-10 GPa (Hirschmann 2000 Eq. 1: DeltaT_s(P) = 132.899*P -
// 5.104*P^2 in K for P in GPa; Katz et al. 2003 Table 2 rounds quadratic term to -5.1). Adiabatic decompression
// conversion to potential temperature uses secularThermal (alpha, c_p) and tectonicPlates lithosphere density directly;
// above Hirschmann's 10 GPa fit range, C^1 tangent continuation keeps onset strictly monotone at extreme pressures.
inline constexpr double dryPeridotiteSolidusLinearPressureSlopeKelvinPerPascal = 132.899e-9;
inline constexpr double dryPeridotiteSolidusQuadraticPressureSlopeKelvinPerPascalSquared = -5.104e-18;
inline constexpr double dryPeridotiteSolidusQuadraticValidityPressurePascals = 10.0e9;

// Garnet-in / arclogite transition pressures (Green & Ringwood 1967 Fig. 6; Cloos 1993; Kay & Kay 1993;
// Lee & Anderson 2015):
// - Cool thickened mafic crust (~700 C base) crosses the garnet-in gabbro-to-garnet-granulite/eclogite densification
//   boundary around ~0.70 GPa (~24.2 km basalt at 1g), keeping <= 22 km oceanic plateaus untransformed and buoyant
//   (Cloos 1993) while enabling >= 29 km Archean basaltic roots to densify and initiate subduction.
// - Hot arc/lower-crustal mafic cumulates (~1,000-1,100 C) founder as dense garnet-pyroxenite arclogite above
//   ~1.0 GPa (~34.5 km burial at 1g; Lee & Anderson 2015). Both depend on P = columnMass * g and vanish at g = 0.
inline constexpr double garnetGranuliteTransitionPressurePascals = 0.70e9;
inline constexpr double arclogiteTransitionPressurePascals = 1.0e9;

// Anhydrous basalt / quartz-eclogite solidus and pressure-narrowing melting interval across 1-20 GPa (Cohen, Ito &
// Kennedy 1967: ~1,438 K solidus / ~1,663 K liquidus at 1.0 GPa; Pertermann & Hirschmann 2003: G2 pyroxene-eclogite
// 1,583 +/- 12 K solidus and ~190-215 K span at 3.0 GPa vs 1,448 +/- 12 K solidus / 1,688 +/- 15 K liquidus at 2.0 GPa,
// ~10-68 K bulk-composition scatter; Yasuda, Fujii & Kurita 1994: ~1,588 K at 3 GPa to ~2,373 K at 20 GPa with melting
// interval narrowing from 225 K at 1 GPa to <140 K at 5 GPa and <100 K at 20 GPa -> ~2,469 K liquidus vs ~2,473 K).
// Validity: calibrated on 1-20 GPa dry basalt/eclogite; P < 1 GPa holds the 1.0 GPa operational floor (basal remelting
// stays inactive at g = 0 / isothermal / sub-liquidus); P > 20 GPa extrapolates monotonically with >= 95 K span (#405).
inline constexpr double maficRootDryAnatexisSolidusAtOneGigapascalKelvin = 1'438.0;
inline constexpr double maficRootDryAnatexisSolidusPressureScaleKelvin = 118.0;
inline constexpr double maficRootDryAnatexisSolidusPressureExponent = 0.73;
inline constexpr double maficRootDryAnatexisSolidusLiquidusIntervalKelvin = 225.0;
inline constexpr double maficRootDryAnatexisHighPressureIntervalFloorKelvin = 95.0;
inline constexpr double maficRootDryAnatexisIntervalNarrowingPressureScalePascals = 2.8e9;

// Stagnant-lid sub-lithospheric convective rheological temperature scale factor DeltaT_rh = 2.24 * T_m^2 / T_act
// governing the active convective boundary sublayer resistance beneath a melting base (Davaille & Jaupart 1994;
// Solomatov 1995).
inline constexpr double subLithosphericConvectiveRheologicalScaleFactor = 2.24;

// --- 2. DeRivean Continuum Closures, Calibration & Numerical Budgets ---

// Effective ridge decompression melt-onset cutoff (1,423 K, calibrated slightly above Hirschmann 2000's 1,393.8 K
// zero-pressure dry peridotite solidus polynomial to represent finite melt extraction onset), power-law exponent, and
// Archean decompression thickness ceiling (~25 km, Herzberg et al. 2010).
inline constexpr double decompressionMeltOnsetPotentialTemperatureKelvin = 1'423.0;
inline constexpr double maximumRidgeDecompressionCrustThicknessMeters = 25'000.0;
inline constexpr double ridgeDecompressionMeltExponent = 1.5;

// Thresholds identifying a cell as buoyant continental crust vs oceanic crust for boundary-role classification
// and global continental area summaries.
inline constexpr double continentalClassificationMinimumThicknessMeters = 10'000.0;
inline constexpr double continentalClassificationMinimumFelsicFraction = 0.50;
inline constexpr double continentalReferenceThicknessMeters = 35'000.0;

// Age scale over which cooling oceanic lithosphere reaches subduction-initiation depth and converts basaltic crust to
// dense eclogite (~3,500 kg/m^3 > 3,300 kg/m^3 mantle; Cloos 1993; Green & Ringwood 1967). Young hot ridges remain
// positively buoyant and cannot initiate oceanic subduction; mature oceanic plates (> ~15-25 Myr) sink readily.
inline constexpr double slabEclogitizationTransitionAgeSeconds = 25.0e6 * chronology::secondsPerJulianYear;

// Effective net slab-pull transmission closure (Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2002;
// Schellart 2004: ~4.1-6.1 TN/m net trench force after slab bending and mantle viscous drag) calibrated to 15% of raw
// negative buoyancy with an 8 TN/m ceiling.
inline constexpr double slabPullEffectiveTransmissionFactor = 0.15;
inline constexpr double maximumSlabPullForcePerMeterNewtons = 8.0e12;

// Enhanced plate-margin viscous braking during continent-continent collision (scaling up when collisional roots exceed
// 50 km so Himalayan-scale sutures stall convergence and redistribute shortening laterally rather than forming spikes).
inline constexpr double continentalCollisionResistanceMultiplier = 2.5;
inline constexpr double overthickenedCollisionResistanceThicknessMeters = 50'000.0;
inline constexpr double overthickenedCollisionResistanceScaleMeters = 20'000.0;
inline constexpr double maximumContinentalCollisionResistanceMultiplier = 6.0;

// Subduction arc felsic differentiation & continental margin recycling balance
// (Reymer & Schubert 1984; Rudnick 1995; Scholl & von Huene 2007; Clift et al. 2009; Dhuime et al. 2012):
// - 25% of subducted oceanic basalt mass differentiates via hydrous mantle-wedge flux melting into juvenile felsic
//   continental crust on the overriding margin (75% recycles to mantle).
// - Subduction tectonic erosion (4.5% scaled by continental thickness / 35 km) abrades overriding continental margins.
// - Half of subducted marine sediment scrapes off into an accretionary prism; half recycles into the mantle.
inline constexpr double subductionArcFelsicConversionFraction = 0.25;
inline constexpr double subductionTectonicErosionCoefficient = 0.045;
inline constexpr double subductionSedimentAccretionFraction = 0.50;
// Effective hydrous subduction-arc incompatible U/Th/K enrichment (30x over source wedge/slab concentration,
// calibrated to self-regulate continental radiogenic heat toward Dye 2012 / Jaupart & Mareschal 2014 ~6-8 TW) and
// per-subcycle upper-mantle HPE extraction cap preserving strictly non-negative depleted MORB mantle inventory.
inline constexpr double subductionArcFelsicRadiogenicEnrichmentFactor = 30.0;
inline constexpr double maximumCellRadiogenicExtractionFractionPerSubcycle = 0.25;

// Thin-viscous-sheet gravitational lateral spreading of overthickened crust (England & McKenzie 1982; Bird 1991):
// gravity-scaled nonlinear ductile lower-crust spreading above 36 km (continental) and 26 km (mafic oceanic plateaus)
// turns rapid Archean and modern collisions into realistic plateaus while conserving 100% of crustal mass.
inline constexpr double orogenicLateralSpreadingThresholdMeters = 36'000.0;
inline constexpr double maficPlateauLateralSpreadingThresholdMeters = 26'000.0;
inline constexpr double orogenicLateralSpreadingDiffusivitySquareMetersPerSecond = 8.0e-3;
inline constexpr double orogenicLateralSpreadingNonlinearThicknessScaleMeters = 10'000.0;
inline constexpr double collisionalStackingSofteningThicknessMeters = 50'000.0;
inline constexpr double collisionalStackingSofteningScaleMeters = 12'000.0;

// Pressure-gated arclogite / lower-crust delamination back into the mantle (Kay & Kay 1993; Cohen, Ito & Kennedy 1967;
// Pertermann & Hirschmann 2003; Yasuda, Fujii & Kurita 1994; Rapp & Watson 1995; Foley et al. 2002; Rapp et al. 2003;
// Johnson et al. 2014; Lee & Anderson 2015; Shaw 1970):
// - Dense solid mafic lower-crustal cumulates buried past 1.0 GPa founder on a 12 Myr scale via exact generalized
//   mixed-column Bernoulli pressure relaxation gated continuously by both bulk crust solid fraction (phi_crust < 0.40)
//   and local mafic-root residual solid fraction (1 - F_dry, vanishing smoothly at T_liquidus(P) so a wholly molten
//   root produces zero solid eclogite restite and zero solid-root anatexis).
// - In the current anhydrous (pre-hydrosphere) Phase 2 model, Moho temperatures between T_solidus(P) and T_liquidus(P)
//   drive smooth silicic extraction peaking at maficRootAnatexisSilicicPeakMeltFraction (0.40, aligned with the upper
//   edge of Rapp & Watson 1995's 10-40% TTG-producing partial-melting window within their broader 0.8-3.2 GPa /
//   1,273-1,423 K hydrated metabasalt dehydration-melting experiments; shape, 1% dry segregation cap, single-curve
//   1,820-2,420 K bulk-silicate enthalpy approximation, and inherited 30x arc HPE factor giving D_bulk ~ 0.0333 and
//   ~26.0x average enrichment at 1% extraction via Shaw 1970 are Section 2 #405 closures pending Phase 3 hydration).
// - Ultra-deep collisional lower-crust roots exceeding 1.6 GPa (~59 km at 1g) founder on an 8 Myr scale.
// Both vanish identically at g = 0 because lithostatic pressure P = columnMass * g = 0.
inline constexpr double deepLowerCrustDelaminationPressurePascals = 1.6e9;
inline constexpr double maficArclogiteExcessPressureScalePascals = 0.35e9;
inline constexpr double deepLowerCrustExcessPressureScalePascals = 0.25e9;
inline constexpr double maficArclogiteDelaminationTimescaleSeconds = 12.0e6 * chronology::secondsPerJulianYear;
inline constexpr double deepLowerCrustDelaminationTimescaleSeconds = 8.0e6 * chronology::secondsPerJulianYear;
inline constexpr double maficRootAnatexisSilicicPeakMeltFraction = 0.40;
inline constexpr double maficRootAnatexisMaximumFelsicConversionFraction = 0.01;

// Intraplate mantle decompression volcanism broad-cell subgrid closure (McKenzie & Bickle 1988; White & McKenzie 1995;
// Hirschmann 2000; Katz et al. 2003; Crisp 1984; Shaw 1970): ascending mantle decompresses only to the compacted
// lithospheric-lid base pressure P_lid (EvaluateCrustStratigraphy) anchored to DeRivean's operational 1,423 K MORB
// onset (offset above Hirschmann 2000's 1,393.81 K and Katz et al. 2003 Table 2's 1,358.85 K). The productivity factor
// (0.002), shared 200 K normalization (1,623 - 1,423 K), donorSolid * substrateSolid coherence product, shared 100 m
// crust-cover taper (crustVolatileSealingThicknessMeters), and independent ridge vs upwelling decompression accounting
// (~48.8% of cumulative 0-4.568 Gyr hotspot basalt on default Seed 42 L=4 SecularThermalConfiguration lands on cells
// adjacent to DivergentRidge/ContinentalRift edges, ~14.8% area) are Section 2 closures slated for explicit calibration
// and ridge-overlap policy under #405 (cross-process Rayleigh HPE budget unification tracked under #401).
inline constexpr double hotspotVolcanicMeltExtractionEfficiency = 0.002;

// DeRivean closure timescale (100 kyr) for thermodynamic phase liquefaction and magma-ocean re-incorporation once
// local crust melt fraction exceeds rheological lockup (phi > 0.40, Solomatov 2000): chosen on the conductive
// thermal-diffusion scale of a 2-4 km chilled lid (H^2 / kappa ~ 125-500 kyr, Turcotte & Schubert 2014 Ch. 4) and
// well shorter than the ~1 Myr magma-ocean solidification epoch so liquefied crust assimilates smoothly without
// numerical stiffness. Independent of gravity because crystal-matrix liquefaction above phi = 0.40 is thermodynamic;
// vanishes continuously as phi -> 0.40+ and conserves mass, enthalpy, and HPE locally.
inline constexpr double moltenCrustAssimilationTimescaleSeconds = 1.0e5 * chronology::secondsPerJulianYear;

// Conservative finite-volume crust advection subcycling & mass-conservation tolerances.
inline constexpr double crustAdvectionMaximumCourantNumber = 0.40;
inline constexpr std::size_t crustMaximumAdvectionSubcycles = 256U;
inline constexpr double crustMassBalanceRelativeTolerance = 1.0e-12;
inline constexpr double crustMassBalanceAccumulatedL1RelativeTolerance = 1.0e-11;
inline constexpr double minimumCrustMassColumnKilogramsPerSquareMeter = 1.0e-6;
inline constexpr double continentalOnsetMinimumAreaFraction = 0.01;

} // namespace derivean::simulation::crustEvolution
