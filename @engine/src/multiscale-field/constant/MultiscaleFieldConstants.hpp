#pragma once

#include <cstdint>

namespace derivean::engine::multiscaleField {

// Physical-geometric wavelengths (meters) spanning Regional (~20-80 km), Meso (~2-15 km), and Site (~0.2-2 km) bands.
inline constexpr double regionalStrikeCurlWavelengthMeters = 58'000.0;
inline constexpr double regionalStrikeSecondaryWavelengthMeters = 31'000.0;
inline constexpr double regionalBeltPrimaryWavelengthMeters = 48'000.0;
inline constexpr double regionalBeltSecondaryWavelengthMeters = 24'000.0;
inline constexpr double regionalWatershedPrimaryWavelengthMeters = 62'000.0;
inline constexpr double regionalWatershedSecondaryWavelengthMeters = 29'000.0;
inline constexpr double regionalMaximumStrikeDeviationRadians = 0.58;

inline constexpr double mesoPrimaryWavelengthMeters = 10'800.0;
inline constexpr double mesoSecondaryWavelengthMeters = 5'200.0;
inline constexpr double mesoTertiaryWavelengthMeters = 2'550.0;
inline constexpr double mesoEscarpmentWavelengthMeters = 6'800.0;
inline constexpr double mesoFractureCorridorWavelengthMeters = 3'700.0;

inline constexpr double siteOutcropWavelengthMeters = 1'450.0;
inline constexpr double siteDetailWavelengthMeters = 620.0;
inline constexpr double siteCoastalWavelengthMeters = 1'150.0;

// Smooth submerged attenuation boundaries: strictly 0.0 in open deep water beyond deepSubmergedCutoffMeters.
inline constexpr double shallowSubmergedFadeStartMeters = 15.0;
inline constexpr double deepSubmergedCutoffMeters = 180.0;

// Physical scaling bounds for zero-mean mesoscale relief amplitude (meters).
inline constexpr double minimumDryMesoReliefAmplitudeMeters = 18.0;
inline constexpr double maximumMesoReliefAmplitudeMeters = 460.0;
inline constexpr double referencePlanetRadiusMeters = 6'371'000.0;
inline constexpr double secondsPerJulianYear = 31'557'600.0;

// Planetary three-cell (Hadley / Ferrel / Polar) atmospheric circulation and Rossby wave modulation constants
// (Holton & Hakim 2013 Ch. 8 & 10; Vallis 2017 Ch. 14; DeRivean continuum-closure amplitudes; docs/credits.md).
inline constexpr double regionalWindRossbyWavelengthUnitSphere = 0.68;
inline constexpr double regionalWindZonalBaseSpeedMetersPerSecond = 68.0;
inline constexpr double regionalWindEquatorialDampingFraction = 0.58;
inline constexpr double regionalWindEquatorialDampingVariance = 0.035;
inline constexpr double regionalWindMidlatitudeBoostMetersPerSecond = 205.0;
inline constexpr double regionalWindMidlatitudePeakSineSquared = 0.50;
inline constexpr double regionalWindMidlatitudeBandVariance = 0.055;
inline constexpr double regionalWindPolarBoostMetersPerSecond = 125.0;
inline constexpr double regionalWindPolarPeakSineSquared = 0.92;
inline constexpr double regionalWindPolarBandVariance = 0.045;
inline constexpr double regionalWindMeridionalBaseCoupling = 0.32;
inline constexpr double regionalWindHadleyMeridionalBoost = 1.40;
inline constexpr double regionalWindHadleyMeridionalVariance = 0.14;
inline constexpr double regionalWindRossbyAmplitudeMetersPerSecond = 1.35;
inline constexpr double regionalWindRossbyPolarFloorFraction = 0.15;

// Sparse preserved impact structure equiangular cubed-sphere cell parameters (Melosh 1989; Putman & Lin 2007;
// docs/credits.md). Target cell width 78 km yields 128 cells/face on Earth with >= 20.4 km corner margin (> 18 km
// maximum basin radius), guaranteeing zero overlap and C^2 continuity across all cell and cube-face seams.
inline constexpr double preservedImpactBasinTargetCellWidthMeters = 78'000.0;
inline constexpr std::uint32_t preservedImpactBasinMinimumCellsPerCubeFace = 8U;
inline constexpr std::uint32_t preservedImpactBasinMaximumCellsPerCubeFace = 512U;
inline constexpr double preservedImpactBasinCellEdgeMarginFraction = 0.32;
inline constexpr double preservedImpactBasinCellOccupancyProbability = 0.28;
inline constexpr double preservedImpactBasinMinimumRadiusMeters = 2'500.0;
inline constexpr double preservedImpactBasinMaximumRadiusMeters = 18'000.0;
inline constexpr double preservedImpactBasinFlatTopRadialFraction = 0.55;
inline constexpr double preservedImpactBasinEdgeSafetyScale = 0.90;

// Deterministic domain separation salts for each independent scale and octave.
inline constexpr std::uint64_t regionalStrikePrimarySalt = 0x5245475354524B31ULL;
inline constexpr std::uint64_t regionalStrikeSecondarySalt = 0x5245475354524B32ULL;
inline constexpr std::uint64_t regionalStrikeFallbackSalt = 0x5245475354524B33ULL;
inline constexpr std::uint64_t regionalBeltPrimarySalt = 0x52454742454C5431ULL;
inline constexpr std::uint64_t regionalBeltSecondarySalt = 0x52454742454C5432ULL;
inline constexpr std::uint64_t regionalWatershedPrimarySalt = 0x5245475741545231ULL;
inline constexpr std::uint64_t regionalWatershedSecondarySalt = 0x5245475741545232ULL;
inline constexpr std::uint64_t regionalWindRossbySalt = 0x524547574E445231ULL;
inline constexpr std::uint64_t regionalPreservedImpactBasinSalt = 0x524547494D504231ULL;

inline constexpr std::uint64_t mesoPrimaryOctaveSalt = 0x4D45534F50524931ULL;
inline constexpr std::uint64_t mesoSecondaryOctaveSalt = 0x4D45534F53454332ULL;
inline constexpr std::uint64_t mesoTertiaryOctaveSalt = 0x4D45534F54455233ULL;
inline constexpr std::uint64_t mesoEscarpmentFieldSalt = 0x4D45534F45534334ULL;
inline constexpr std::uint64_t mesoFractureFieldSalt = 0x4D45534F46524135ULL;

inline constexpr std::uint64_t siteOutcropOctaveSalt = 0x534954454F555431ULL;
inline constexpr std::uint64_t siteDetailOctaveSalt = 0x5349544544455432ULL;
inline constexpr std::uint64_t siteCoastalOctaveSalt = 0x53495445434F4133ULL;

} // namespace derivean::engine::multiscaleField
