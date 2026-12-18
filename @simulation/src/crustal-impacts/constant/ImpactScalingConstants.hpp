#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "history/constant/HistoryConstants.hpp"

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

// Unified physical incoming bolide population (Brown et al. 2002; Neukum, Ivanov & Hartmann 2001;
// Shoemaker 1962; Collins, Melosh & Marcus 2005): ONE continuous projectile SFD dN/dL proportional to L^-3.70
// multiplied by ONE chronology Phi(t) = 1 + c * exp(-t / tau) across live bolides, macro stream, and mesoscale bands.
inline constexpr double earlyBombardmentDecayTimescaleSeconds = 144.0e6 * chronology::secondsPerJulianYear;
inline constexpr double hadeanToPresentFluxContrastRatio = 2.0e4;
inline constexpr double brownModernEarthCumulativeRateAtOneMeterPerYear = 36.982817978042; // 10^1.568 [yr^-1]
inline constexpr double bolideDiameterCumulativeSlope = 2.70;
inline constexpr double bolideDiameterDifferentialSlope = 3.70;
inline constexpr double earthReferenceSurfaceAreaSquareMeters = 5.100644719e14;
inline constexpr double earthReferenceSurfaceAreaSquareKilometers = 5.100644719e8;
inline constexpr double earthReferenceRadiusMeters = 6.371e6;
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

// Holsapple (1993) Table 1 competent-rock / Schmidt & Housen (1987) / Collins, Melosh & Marcus (2005) Pi-group scaling.
inline constexpr double piGroupCouplingExponentMu = 0.55;
inline constexpr double piGroupGravityExponentBeta = 0.22;
inline constexpr double piGroupTransientDiameterCoefficient = 1.28926; // 1.161 * 1.61^0.22 (Collins et al. 2005 Eq. 21)
inline constexpr double piGroupStrengthCouplingCoefficient = 1.0;      // Holsapple (1993) Table 1 hard rock K_2 = 1.0
inline constexpr double transientBowlVolumeGeometricFactor = std::numbers::pi / (16.0 * std::numbers::sqrt2);
inline constexpr double simpleRimToTransientDiameterRatio = 1.25;
inline constexpr double complexRimToTransientDiameterCoefficient = 1.17;
inline constexpr double complexRimTransientDiameterExponent = 1.13;

// Shock heating, Pierazzo, Vickery & Melosh (1997) adiabatic-release melting, and O'Neill et al. (2017) cracking.
// Through-lithosphere plate cracking requires true basin-forming impacts (D_rim >= 250 km and >= 3.5 * H_lith)
// whose transient excavation cavity and shock-damage zone breach the full oceanic lithosphere thickness.
inline constexpr double silicateShockSoundSpeedMetersPerSecond = 5'000.0;
inline constexpr double silicateShockHugoniotSlope = 1.30;
inline constexpr double pierazzoShockMeltEnergyMultiplier = 3.0;
inline constexpr double shockMeltingObliqueVelocityExponent = 0.55;
inline constexpr double shockMeltingOnsetEffectiveSpeedMetersPerSecond = 4'500.0;
inline constexpr double shockMeltingFullEffectiveSpeedMetersPerSecond = 14'500.0;
inline constexpr double giantImpactPlateCrackingMinimumDiameterMeters = 250'000.0;
inline constexpr double giantImpactPlateCrackingMinimumDiameterToLithosphereRatio = 3.5;
inline constexpr double giantImpactFractureOuterRadiusMultiple = 3.4;

// Resolved basin baking threshold factor relative to local Voronoi characteristic cell spacing.
inline constexpr double defaultBakedResolutionDiameterFactor = 2.0;

// High technical runaway safety guard on explicitly tracked sub-resolution macro craters (no artificial 8192 cap).
inline constexpr std::uint32_t defaultMaximumTechnicalMacroCraterCount =
    static_cast<std::uint32_t>(history::defaultMaximumTechnicalRecordsPerChannel);

// Continuous mesoscale diameter bands bridging 40 m up to the 30 km explicit macro bolide boundary:
// Band 0: 4-30 km (Stage A & far Base LOD), Band 1: 1.2-4 km, Band 2: 400-1200 m, Band 3: 130-400 m, Band 4: 40-130 m.
inline constexpr std::uint32_t mesoscaleBandCount = 5U;
inline constexpr std::uint32_t mesoscaleSlotsPerTile = 8U;

// Tectonic, resurfacing, and Solomon, Comer & Head (1982) viscoelastic relaxation parameters.
inline constexpr double craterTectonicDegradationStrainScale = 0.08;
inline constexpr double maximumCraterDegradationFraction = 1.0;
inline constexpr double minimumSurvivingCraterReliefMeters = 5.0;
inline constexpr double maximumCumulativeBurialDepthMeters = 20'000.0;
inline constexpr double craterSubductionErasureThresholdFraction = 0.05;
inline constexpr double craterSeafloorResurfacingErasureThresholdFraction = 0.15;
inline constexpr double craterViscousRelaxationDepthToDiameterRatio = 0.45;
inline constexpr double craterViscousRelaxationMaximumFlowDepthMeters = 35'000.0;
inline constexpr double craterViscousRelaxationReferenceViscosityPascalSeconds = 5.0e20;
inline constexpr double craterViscousRelaxationReferenceTemperatureKelvin = 1000.0;
inline constexpr double craterViscousRelaxationActivationEnergyJoulesPerMole = 2.0e5;

} // namespace derivean::simulation::crustalImpacts
