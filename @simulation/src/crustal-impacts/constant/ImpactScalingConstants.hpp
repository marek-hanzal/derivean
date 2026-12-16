#pragma once

#include "chronology/constant/JulianTime.hpp"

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
inline constexpr double ejectaOpticalBlanketingScaleMeters = 14.0;

// Authoritative diameter bounds spanning eye-level mesoscale bowls to giant orbital basins.
inline constexpr double minimumMesoscaleCraterDiameterMeters = 40.0;
inline constexpr double maximumMesoscaleCraterDiameterMeters = 4000.0;
inline constexpr double minimumMacroCraterDiameterMeters = 4000.0;
inline constexpr double maximumMacroCraterDiameterMeters = 300'000.0;

// Fixed absolute physical time bucket width for exact dt-invariant bolide flux enumeration (25 kyr).
inline constexpr double bolideFluxTimeBucketSeconds = 25'000.0 * chronology::secondsPerJulianYear;

// Physical incoming bolide population parameters (Neukum, Ivanov & Hartmann 2001; Marchi et al. 2014;
// Shoemaker 1962; Collins, Melosh & Marcus 2005).
inline constexpr double earlyBombardmentDecayTimescaleSeconds = 144.0e6 * chronology::secondsPerJulianYear;
inline constexpr double hadeanToPresentFluxContrastRatio = 2.0e4;
inline constexpr double initialHadeanOneKilometerFluxPerSquareKilometerPerMegayear = 0.010;
inline constexpr double initialHadeanMacroImpactsPerMegayearAtEarthArea = 260.0;
inline constexpr double earthReferenceSurfaceAreaSquareMeters = 5.100644719e14;
inline constexpr double differentialSizeFrequencyExponent = 3.0;

// Physical projectile diameter range [220 m, 30 km] and differential slope producing D = 4..300 km craters on Earth.
inline constexpr double minimumExplicitBolideDiameterMeters = 220.0;
inline constexpr double maximumExplicitBolideDiameterMeters = 30'000.0;
inline constexpr double bolideDiameterDifferentialSlope = 2.75;
// Rayleigh approach-velocity scale [m/s] yielding median v_infinity ~= 12.4 km/s and Earth impact speed ~= 17 km/s.
inline constexpr double bolideHyperbolicApproachSpeedScaleMetersPerSecond = 10'500.0;
inline constexpr double minimumBolideHyperbolicApproachSpeedMetersPerSecond = 1'000.0;
inline constexpr double maximumBolideHyperbolicApproachSpeedMetersPerSecond = 40'000.0;
// Metallic iron-nickel fraction of incoming planetary bolide flux (~8%; chondritic silicate ~92%).
inline constexpr double metallicBolidePopulationFraction = 0.08;

// Holsapple (1993) / Schmidt & Housen (1987) / Collins, Melosh & Marcus (2005) competent-rock Pi-group scaling.
inline constexpr double piGroupCouplingExponentMu = 0.55;
inline constexpr double piGroupGravityExponentBeta = 0.22;
inline constexpr double piGroupTransientDiameterCoefficient = 1.28926; // 1.161 * 1.61^0.22 (Collins et al. 2005 Eq. 21)
inline constexpr double piGroupStrengthCouplingCoefficient = 0.25;
inline constexpr double simpleRimToTransientDiameterRatio = 1.25;
inline constexpr double complexRimToTransientDiameterCoefficient = 1.17;
inline constexpr double complexRimTransientDiameterExponent = 1.13;

// Shock heating, Pierazzo & Melosh (2000) impact melting, and O'Neill et al. (2017) lithospheric cracking thresholds.
inline constexpr double silicateShockSoundSpeedMetersPerSecond = 5'000.0;
inline constexpr double silicateShockHugoniotSlope = 1.30;
inline constexpr double shockMeltingOnsetVerticalSpeedMetersPerSecond = 5'000.0;
inline constexpr double shockMeltingFullVerticalSpeedMetersPerSecond = 14'000.0;
inline constexpr double giantImpactPlateCrackingMinimumDiameterMeters = 25'000.0;
inline constexpr double giantImpactFractureOuterRadiusMultiple = 3.4;

// Resolved basin baking threshold factor relative to local Voronoi characteristic cell spacing.
inline constexpr double defaultBakedResolutionDiameterFactor = 2.0;

// Archive-safe upper bound on explicitly tracked sub-resolution macro craters.
inline constexpr std::uint32_t maximumSurvivingMacroCraterCount = 8192U;

// Mesoscale logarithmic diameter octaves (Band 0: 1.2-4 km, Band 1: 400-1200 m, Band 2: 130-400 m, Band 3: 40-130 m).
inline constexpr std::uint32_t mesoscaleBandCount = 4U;
inline constexpr std::uint32_t mesoscaleSlotsPerTile = 8U;

// Tectonic and visco-plastic relaxation timescale parameters.
inline constexpr double craterTectonicDegradationStrainScale = 0.08;
inline constexpr double maximumCraterDegradationFraction = 0.92;
inline constexpr double maximumCumulativeBurialDepthMeters = 20'000.0;

} // namespace derivean::simulation::crustalImpacts
