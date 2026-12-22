#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "history/constant/HistoryConstants.hpp"

#include <array>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

// Primary physical crater morphometry & gravity scaling constants (Pike 1977; Melosh 1989; Holsapple 1993).
inline constexpr double earthReferenceSurfaceGravityMetersPerSecondSquared = 9.81;
inline constexpr double simpleToComplexReferenceDiameterMeters = 3200.0;
inline constexpr double simpleCraterDepthToDiameterRatio = 0.20;
inline constexpr double complexCraterDepthPowerLawExponent = 0.30;
inline constexpr double centralPeakHeightPowerLawExponent = 0.51;
inline constexpr double centralPeakReferenceAmplitudeFactor = 0.22;
inline constexpr double maximumCentralPeakToExcavationRatio = 0.52;
inline constexpr double peakRingTransitionStartDiameterMeters = 60'000.0;
inline constexpr double peakRingTransitionEndDiameterMeters = 120'000.0;
inline constexpr double peakRingNormalizedRadius = 0.28;

// Continuous ejecta outer cutoff multiples and radial power-law exponent (Melosh 1989, Ch. 6).
inline constexpr double simpleEjectaOuterRadiusMultiple = 3.5;
inline constexpr double complexEjectaOuterRadiusMultiple = 3.0;
inline constexpr double ejectaThicknessPowerLawExponent = 3.0;

// Oblique impact ellipticity and asymmetric ejecta thresholds (Gault & Wedekind 1978; Bottke et al. 2000;
// Collins et al. 2011).
inline constexpr double obliqueEjectaThresholdRadians = 0.25 * std::numbers::pi;                // 45 degrees
inline constexpr double obliqueWingOnsetAngleRadians = (35.0 / 180.0) * std::numbers::pi;       // 35 degrees
inline constexpr double obliqueDownrangePeakAngleRadians = (22.0 / 180.0) * std::numbers::pi;   // 22 degrees
inline constexpr double grazingEllipticityThresholdRadians = (15.0 / 180.0) * std::numbers::pi; // 15 degrees
inline constexpr double ultraGrazingReferenceAngleRadians = (4.0 / 180.0) * std::numbers::pi;   // 4 degrees
inline constexpr double maximumGrazingAspectRatioExcess = 1.35; // Up to 2.35x Messier-like elongation at <= 4 deg
inline constexpr double obliqueEjectaModulationBlendStart = 1.0;
inline constexpr double obliqueEjectaModulationBlendEnd = 1.15;
inline constexpr double obliqueDownrangeDipoleAmplitude = 0.48;
inline constexpr double grazingDipoleReductionAmplitude = 0.34;
inline constexpr double obliqueWingQuadrupoleBaseAmplitude = 0.12;
inline constexpr double grazingButterflyQuadrupoleExcess = 0.29;
inline constexpr double maximumObliqueHarmonicCoefficientSum = 0.92;
inline constexpr double ejectaThicknessRampStartNormalizedRadius = 0.84;
inline constexpr double ejectaThicknessRampEndNormalizedRadius = 1.08;
// DeRivean continuum optical blanketing scale [m] for fresh pulverized ejecta (unvalidated continuum choice motivated
// by Melosh 1989 Ch. 6 decimeter-scale continuous ejecta albedo contrast; sensitivity verified across 0.5x..2.0x).
inline constexpr double ejectaOpticalBlanketingScaleMeters = 0.30;
// Maximum ejected primary boulder scaling B_max = 0.29 * D^(2/3) (Bart & Melosh 2007, GRL 34, L07203, Eq. 2 & Fig. 3,
// fitted on 18 lunar craters; validated against withheld post-2007 LROC NAC measurements of Censorinus D = 3.8 km
// [Krishna & Kumar 2016, max boulder ~78 m] and Cone Crater D = 340 m [Watkins et al. 2019, boulders up to ~8 m within
// 2 R] in ColumnImpactsTests.cpp; spatial decay from Bart & Melosh 2010, Icarus 209, 337-357).
// Rim-radius geometric cap (0.18 * R_rim) and extension across non-lunar gravities/lithologies are uncalibrated bounds.
inline constexpr double ejectedBoulderMaximumDiameterCoefficient = 0.29;
inline constexpr double ejectedBoulderMaximumRimRadiusFraction = 0.18;
// DeRivean continuum impact-gardened regolith saturation fluence [craters >= 1 km per km^2] and recent-burial
// attenuation depth [m] (uncalibrated continuum parameters motivated by Melosh 1989 Ch. 10, Fassett & Thomson 2014,
// and Bart et al. 2011 LROC lunar mare ~2-4 m vs highlands ~6-8 m regolith contrast; sensitivity verified across
// 0.5x..2.0x in ColumnImpactsTests.cpp; non-lunar gravity/atmosphere/lithology scaling remains an unmeasured gap).
inline constexpr double gardenedRegolithSaturationFluencePerSquareKilometer = 0.0008;
inline constexpr double gardenedRegolithBurialAttenuationDepthMeters = 15.0;

// Authoritative diameter bounds spanning eye-level mesoscale bowls to giant orbital basins.
inline constexpr double minimumMesoscaleCraterDiameterMeters = 40.0;
inline constexpr double maximumMesoscaleCraterDiameterMeters = 4000.0;
inline constexpr double minimumMacroCraterDiameterMeters = 4000.0;
// Physical upper bound on resolved planetary impact basin rim diameter relative to planetary radius (0.45 * R_planet,
// ~2,867 km on Earth: unlocks resolved L5/L6 giant basins without artificial 300 km censoring while keeping continuous
// 3 * R_rim ejecta blankets strictly within one hemisphere). Sub-resolution analytical catalog records stay capped at
// 0.25 * R_planet so a single sub-resolution crater on a coarse grid never swallows the globe.
inline constexpr double maximumPlanetaryBasinDiameterRadiusFraction = 0.45;
inline constexpr double maximumSubResolutionMacroCraterDiameterRadiusFraction = 0.25;

// Fixed absolute physical time bucket width for exact dt-invariant bolide flux enumeration (25 kyr).
inline constexpr double bolideFluxTimeBucketSeconds = 25'000.0 * chronology::secondsPerJulianYear;
inline constexpr std::uint64_t fallbackNonZeroBombardmentSeed = 0x517CC1B727220A95ULL;

// Unified physical incoming bolide population (Brown et al. 2002; Stuart & Binzel 2004; Neukum, Ivanov & Hartmann
// 2001; Shoemaker 1962; Collins, Melosh & Marcus 2005): exact Brown et al. (2002) dN/dL proportional to L^-3.70 below
// 100 m continuously joined in cumulative rate N(>L) at 100 m to the shallower km-scale NEO slope (cumulative 2.08,
// differential 3.08, matching ~1 per 816 kyr >= 1 km and ~1 per 98 Myr >= 10 km on modern Earth) multiplied by ONE
// chronology Phi(t) = 1 + c * exp(-t / tau) across live bolides, macro stream, and mesoscale bands.
inline constexpr double earlyBombardmentDecayTimescaleSeconds = 144.0e6 * chronology::secondsPerJulianYear;
inline constexpr double hadeanToPresentFluxContrastRatio = 2.0e4;
inline constexpr double brownModernEarthCumulativeRateAtOneMeterPerYear = 36.982817978042; // 10^1.568 [yr^-1]
inline constexpr double bolideSizeFrequencyBreakDiameterMeters = 100.0;
inline constexpr double bolideDiameterCumulativeSlope = 2.70;
inline constexpr double bolideDiameterDifferentialSlope = 3.70;
inline constexpr double largeBolideDiameterCumulativeSlope = 2.08;
inline constexpr double largeBolideDiameterDifferentialSlope = 3.08;
inline constexpr double earthReferenceSurfaceAreaSquareMeters = 5.100644719e14;
inline constexpr double earthReferenceSurfaceAreaSquareKilometers = 5.100644719e8;
inline constexpr double earthReferenceRadiusMeters = 6.371e6;
inline constexpr double earthReferenceEscapeVelocityMetersPerSecond = 11'186.0;
inline constexpr double referenceBolideApproachSpeedMetersPerSecond = 12'400.0;
inline constexpr double nominalOneKilometerCraterProjectileDiameterMeters = 37.3;
inline constexpr double differentialSizeFrequencyExponent = 3.0;

// Explicit macro bolide stream [2.2 km, 30 km] (~30..300 km craters on Earth); live local bolides span [0.5 m, 2.2 km]
// seamlessly from the exact same differential flux density with zero discontinuity at 12 m, 220 m, or 2.2 km.
inline constexpr double minimumExplicitBolideDiameterMeters = 2'200.0;
inline constexpr double maximumExplicitBolideDiameterMeters = 30'000.0;
// Rayleigh approach-velocity scale [m/s] yielding median v_infinity ~= 12.4 km/s and Earth impact speed ~= 17 km/s.
inline constexpr double bolideHyperbolicApproachSpeedScaleMetersPerSecond = 10'500.0;
inline constexpr double minimumBolideHyperbolicApproachSpeedMetersPerSecond = 1'000.0;
inline constexpr double maximumBolideHyperbolicApproachSpeedMetersPerSecond = 40'000.0;
// Metallic iron-nickel fraction of incoming planetary bolide flux (~8%; chondritic silicate ~92%).
inline constexpr double metallicBolidePopulationFraction = 0.08;

// Atmospheric entry aerodynamic drag, ram-pressure yield strength, and pancake dispersion constants (Chyba, Thomas &
// Zahnle 1993; Hills & Goda 1993; Collins, Melosh & Marcus 2005 Eqs. 7-18; docs/credits.md):
//   C_D = 2.0 (hypersonic blunt-body drag), f_p = 7.0 (pancake disruption width factor),
//   log10(Y_i [Pa]) = 2.107 + 0.0624 * sqrt(rho_i [kg/m^3]).
inline constexpr double bolideAtmosphericDragCoefficient = 2.0;
inline constexpr double bolidePancakeDisruptionFactor = 7.0;
inline constexpr double bolideYieldStrengthLogIntercept = 2.107;
inline constexpr double bolideYieldStrengthDensityRootCoefficient = 0.0624;
// Below ~500 m/s surface arrival speed, decelerated meteorites produce strewn-field impact pits rather than
// hypervelocity shock-excavated craters (Collins, Melosh & Marcus 2005; Melosh 1989).
inline constexpr double minimumCrateringSurfaceSpeedMetersPerSecond = 500.0;
// Altitude fraction of atmospheric scale height over which a near-ground pancake breakup (z_b in [0, 0.25 * H])
// transitions smoothly from a fragmented surface impact into a complete atmospheric airburst (zero cliff at z_b == 0).
inline constexpr double airburstCompleteTransitionScaleHeightFraction = 0.25;

// Holsapple (1993) Table 1 competent-rock / Schmidt & Housen (1987) / Collins, Melosh & Marcus (2005) Pi-group scaling.
// Uses Holsapple's exact radius-based pi_2 = g * a / v^2 (a = L / 2) paired directly with Table 1 hard-rock K_2 = 1.0,
// and gravity-regime diameter coefficient 1.161 * 2^(-0.22) = 0.9967944666992801 reducing algebraically to Collins,
// Melosh & Marcus (2005) Eq. 21 in the gravity limit without the 3.22x diameter-vs-radius convention mismatch.
inline constexpr double piGroupCouplingExponentMu = 0.55;
inline constexpr double piGroupGravityExponentBeta = 0.22;
inline constexpr double piGroupTransientDiameterCoefficient = 0.9967944666992801; // 1.161 * 2^(-0.22)
inline constexpr double piGroupStrengthCouplingCoefficient = 1.0;                 // Holsapple (1993) Table 1 K_2 = 1.0
inline constexpr double transientBowlVolumeGeometricFactor = std::numbers::pi / (16.0 * std::numbers::sqrt2);
inline constexpr double simpleRimToTransientDiameterRatio = 1.25;
inline constexpr double complexRimToTransientDiameterCoefficient = 1.17;
inline constexpr double complexRimTransientDiameterExponent = 1.13;

// Shock heating (O'Keefe & Ahrens 1977), Pierazzo, Vickery & Melosh (1997) adiabatic-release melting, seismic
// efficiency (Teanby & Wookey 2011; Daubar et al. 2018), and continuous Melosh (1989) shock-attenuation plate damage
// motivated by O'Neill et al. (2017, 2020) without discontinuous onset cliffs or procedural radial fracture wedges.
inline constexpr double silicateShockSoundSpeedMetersPerSecond = 5'000.0;
inline constexpr double silicateShockHugoniotSlope = 1.30;
inline constexpr double impactSeismicRadiatedEnergyEfficiency = 1.0e-4;
inline constexpr double pierazzoShockMeltEnergyMultiplier = 3.0;
inline constexpr double shockMeltingObliqueVelocityExponent = 0.55;
inline constexpr double shockMeltingOnsetEffectiveSpeedMetersPerSecond = 4'500.0;
inline constexpr double shockMeltingFullEffectiveSpeedMetersPerSecond = 14'500.0;
inline constexpr double solidCrustMobilityCompetenceStart = 0.25;
inline constexpr double solidCrustMobilityCompetenceEnd = 0.75;
// Melosh (1989, Ch. 5 & 7) and O'Neill et al. (2017, Nature Geoscience 10, 793-797) physical through-lithosphere
// transient-cavity penetration gate: lithosphericPenetrationRatio = transientDepthMeters / lithosphereThicknessMeters,
// where transientDepthMeters = D_tc / (2 * sqrt(2)). Smooth C^1 onset from 0.0 at ratio 1.0 to full plate cracking at
// 1.45 so thin Hadean lithosphere cracks cleanly for smaller basin impactors while thick cratonic keels resist.
inline constexpr double minimumPlateCrackingLithosphereThicknessMeters = 2'000.0;
inline constexpr double giantImpactPlateCrackingFullPenetrationRatio = 1.45;
inline constexpr double giantImpactShockPressureOnsetPascals = 2.0e9;
inline constexpr double giantImpactShockPressureFullPascals = 10.0e9;
inline constexpr double rockShockDynamicShatteringYieldMultiple = 200.0;
inline constexpr double giantImpactFractureOuterRadiusMultiple = 3.4;

// Resolved basin baking threshold factor relative to local Voronoi characteristic cell spacing.
inline constexpr double defaultBakedResolutionDiameterFactor = 2.0;

// High technical runaway safety guard on explicitly tracked sub-resolution macro craters (no artificial 8192 cap).
inline constexpr std::uint32_t defaultMaximumTechnicalMacroCraterCount =
    static_cast<std::uint32_t>(history::defaultMaximumTechnicalRecordsPerChannel);

// Continuous mesoscale diameter bands bridging 40 m up to the 30 km explicit macro bolide boundary:
// Band 0: 4-30 km (Stage A & far Base LOD), Band 1: 1.2-4 km, Band 2: 400-1200 m, Band 3: 130-400 m, Band 4: 40-130 m.
// Per-band slot counts per fluence bin keep Hartmann geometric area per bin uniform (~2.0-2.3%) across all 5 bands
// while normalizing each band's fluence bin width to the exact Neukum D^-2 cumulative integral over [D_min, D_max].
inline constexpr std::uint32_t mesoscaleBandCount = 5U;
inline constexpr std::array<double, mesoscaleBandCount> mesoscaleBandMinimumDiameterMeters{4000.0, 1200.0, 400.0, 130.0,
                                                                                           40.0};
inline constexpr std::array<double, mesoscaleBandCount> mesoscaleBandMaximumDiameterMeters{30000.0, 4000.0, 1200.0,
                                                                                           400.0, 130.0};
inline constexpr std::array<std::uint32_t, mesoscaleBandCount> mesoscaleBandSlotsPerFluenceBin{24U, 6U, 6U, 6U, 6U};

// Tectonic, dt-independent resurfacing, and Solomon, Comer & Head (1982) viscoelastic relaxation parameters
// (effective viscosity is evaluated directly from authoritative ShearViscosity.cpp EOS rheology).
inline constexpr double craterTectonicDegradationStrainScale = 0.08;
inline constexpr double maximumCraterDegradationFraction = 1.0;
inline constexpr double minimumSurvivingCraterReliefMeters = 5.0;
inline constexpr double maximumCumulativeBurialDepthMeters = 20'000.0;
inline constexpr double craterViscousRelaxationDepthToDiameterRatio = 0.45;
inline constexpr double craterViscousRelaxationMaximumFlowDepthMeters = 35'000.0;
inline constexpr double craterMesoscaleThermalRelaxationReferenceDiameterMeters = 1'000.0;

} // namespace derivean::simulation::crustalImpacts
