#pragma once

#include <cstdint>
#include <numbers>

namespace derivean::engine::brittleDiscontinuity {

// Reference planetary geometry and linear elasticity parameters
// (Okada 1985, BSSA 75(4):1135-1154, DOI 10.1785/BSSA0750041135; docs/credits.md).
inline constexpr double referencePlanetRadiusMeters = 6'371'000.0;
inline constexpr double minimumPlanetRadiusMeters = 10'000.0;
inline constexpr double defaultElasticPoissonRatio = 0.25;
inline constexpr double minimumElasticPoissonRatio = 0.0;
inline constexpr double maximumElasticPoissonRatio = 0.49;
inline constexpr double verticalDipCosineSwitchThreshold = 1.0e-4;
inline constexpr double okadaSingularityToleranceMeters = 1.0e-12;
inline constexpr double degreesToRadiansFactor = std::numbers::pi / 180.0;

// Finite shear discontinuity kinematic bounds driven by continuum strain regime.
inline constexpr double minimumStrikeLengthMeters = 5'000.0;
inline constexpr double maximumStrikeLengthMeters = 120'000.0;
inline constexpr double minimumDipAngleRadians = 25.0 * degreesToRadiansFactor;
inline constexpr double maximumDipAngleRadians = 82.0 * degreesToRadiansFactor;
inline constexpr double compressionalDipLowerRadians = 25.0 * degreesToRadiansFactor;
inline constexpr double compressionalDipUpperRadians = 42.0 * degreesToRadiansFactor;
inline constexpr double extensionalDipLowerRadians = 55.0 * degreesToRadiansFactor;
inline constexpr double extensionalDipUpperRadians = 72.0 * degreesToRadiansFactor;
inline constexpr double transcurrentDipLowerRadians = 74.0 * degreesToRadiansFactor;
inline constexpr double transcurrentDipUpperRadians = 82.0 * degreesToRadiansFactor;
inline constexpr double minimumVerticalScarpOffsetMeters = 100.0;
inline constexpr double maximumVerticalScarpOffsetMeters = 1'800.0;
inline constexpr double minimumDownDipAspectRatio = 0.30;
inline constexpr double maximumDownDipAspectRatio = 0.55;
inline constexpr double minimumCrushedZoneHalfWidthMeters = 35.0;
inline constexpr double maximumCrushedZoneHalfWidthMeters = 320.0;
inline constexpr double crushedZoneSupportWidthMultiplier = 2.5;
inline constexpr double maximumCrushedZoneDamageAddition = 0.75;

// Exact 3x3x3 spherical shell-lattice containment invariants:
// Jitter in [0.25, 0.75] and radial shell half-thickness <= 0.45 * spacing guarantee every site outside the
// visited 3x3x3 cell neighborhood projects at least (1.25 - 0.45) * spacing = 0.80 * spacing away.
// Compact support <= 0.75 * spacing guarantees bit-exact zero-seam continuity across arbitrary tile boundaries.
inline constexpr double structuralLatticeJitterMinimum = 0.25;
inline constexpr double structuralLatticeJitterSpan = 0.50;
inline constexpr double structuralLatticeShellHalfThicknessRatio = 0.45;
inline constexpr double structuralLatticeMaximumSupportRatio = 0.75;
inline constexpr double structuralSupportPlateauFraction = 0.58;

// Macro shear tier: 30-120 km strike length, plateau 69.6 km > 60 km half-length for undistorted near-field jump.
inline constexpr double macroShearLatticeSpacingMeters = 160'000.0;
inline constexpr double macroShearSupportRadiusMeters = 120'000.0;
inline constexpr double macroShearPlateauRadiusMeters =
    macroShearSupportRadiusMeters * structuralSupportPlateauFraction;
inline constexpr double macroStrikeLengthLowerMeters = 30'000.0;
inline constexpr double macroStrikeLengthUpperMeters = 120'000.0;
static_assert(macroShearSupportRadiusMeters <= structuralLatticeMaximumSupportRatio * macroShearLatticeSpacingMeters);
static_assert(0.5 * macroStrikeLengthUpperMeters <= macroShearPlateauRadiusMeters);

// Meso shear tier: 5-28 km strike length.
inline constexpr double mesoShearLatticeSpacingMeters = 44'000.0;
inline constexpr double mesoShearSupportRadiusMeters = 33'000.0;
inline constexpr double mesoShearPlateauRadiusMeters = mesoShearSupportRadiusMeters * structuralSupportPlateauFraction;
inline constexpr double mesoStrikeLengthLowerMeters = 5'000.0;
inline constexpr double mesoStrikeLengthUpperMeters = 28'000.0;
static_assert(mesoShearSupportRadiusMeters <= structuralLatticeMaximumSupportRatio * mesoShearLatticeSpacingMeters);
static_assert(0.5 * mesoStrikeLengthUpperMeters <= mesoShearPlateauRadiusMeters);

// Biot (1961) compressional continuum fold warping bounds (GSA Bulletin 72(11):1595-1620; docs/credits.md).
inline constexpr double foldLatticeSpacingMeters = 48'000.0;
inline constexpr double foldSupportRadiusMeters = 36'000.0;
inline constexpr double minimumFoldWavelengthMeters = 2'500.0;
inline constexpr double maximumFoldWavelengthMeters = 24'000.0;
inline constexpr double minimumFoldViscosityContrast = 2.0;
inline constexpr double maximumFoldViscosityContrast = 500.0;
inline constexpr double maximumFoldLimbDipRadians = 38.0 * degreesToRadiansFactor;
inline constexpr double foldAmplitudeLimitingMeters = 1'600.0;
static_assert(foldSupportRadiusMeters <= structuralLatticeMaximumSupportRatio * foldLatticeSpacingMeters);

// Cross-cutting intrusive sheet and cylindrical conduit geometry with contact metamorphic aureoles.
inline constexpr double intrusionLatticeSpacingMeters = 32'000.0;
inline constexpr double intrusionSupportRadiusMeters = 24'000.0;
inline constexpr double minimumSheetHalfThicknessMeters = 12.0;
inline constexpr double maximumSheetHalfThicknessMeters = 180.0;
inline constexpr double minimumSheetAlongStrikeHalfLengthMeters = 1'200.0;
inline constexpr double maximumSheetAlongStrikeHalfLengthMeters = 12'000.0;
inline constexpr double minimumConduitRadiusMeters = 45.0;
inline constexpr double maximumConduitRadiusMeters = 420.0;
inline constexpr double contactAureoleWidthMultiplier = 1.8;
inline constexpr double maximumContactAureoleCementationBoost = 0.45;
static_assert(intrusionSupportRadiusMeters <= structuralLatticeMaximumSupportRatio * intrusionLatticeSpacingMeters);
static_assert(maximumSheetAlongStrikeHalfLengthMeters <= intrusionSupportRadiusMeters);

// Ladeira & Price (1981) bed-thickness-scaled joint cleavage constants
// (J. Struct. Geol. 3(2):179-183, DOI 10.1016/0191-8141(81)90013-4; docs/credits.md).
inline constexpr double minimumJointSpacingMeters = 0.08;
inline constexpr double maximumAsymptoticJointSpacingMeters = 18.0;
inline constexpr double thinBedJointSpacingSlopeCompetent = 1.15;
inline constexpr double thinBedJointSpacingSlopeWeak = 0.45;
inline constexpr double orthogonalJointIntersectionRadians = 0.5 * std::numbers::pi;
inline constexpr double conjugateShearIntersectionRadians = 60.0 * degreesToRadiansFactor;
inline constexpr double minimumHydraulicFractureApertureMeters = 1.0e-5;
inline constexpr double maximumHydraulicFractureApertureMeters = 2.5e-3;

// Independent 64-bit deterministic seed salts per structural shell-lattice tier.
inline constexpr std::uint64_t defaultStructuralSeed = 0x5354525543543537ULL;
inline constexpr std::uint64_t macroShearLatticeSeedSalt = 0x9E3779B97F4A7C15ULL;
inline constexpr std::uint64_t mesoShearLatticeSeedSalt = 0xBF58476D1CE4E5B9ULL;
inline constexpr std::uint64_t foldLatticeSeedSalt = 0x94D049BB133111EBULL;
inline constexpr std::uint64_t intrusionLatticeSeedSalt = 0xD6E8FEB86659FD93ULL;

// Reference tectonic strain rate scales for continuum activation gating [1/s].
inline constexpr double referenceConvergenceRatePerSecond = 1.0e-15;
inline constexpr double referenceShearStrainRatePerSecond = 1.0e-15;

} // namespace derivean::engine::brittleDiscontinuity
