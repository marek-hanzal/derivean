#pragma once

#include <cstdint>
#include <numbers>

namespace derivean::engine::tectonicRelief {

// Canonical deterministic world-space lattice seed anchoring landforms across deep-time revisions.
inline constexpr std::uint64_t defaultTectonicDetailSeed = 0x544543544F4E4943ULL;

// Default Anderson (1905) fault dips for silicate friction mu = 0.60 when a column has fossil/relict relief.
inline constexpr double defaultThrustFaultDipRadians = 29.5 * std::numbers::pi / 180.0;
inline constexpr double defaultNormalFaultDipRadians = 60.5 * std::numbers::pi / 180.0;
inline constexpr double defaultStrikeSlipFaultDipRadians = 90.0 * std::numbers::pi / 180.0;

// Multi-scale landform wavelengths spanning macro belts (~20 km), meso scarps (~1 km), and basalt dunes (~18-2600 m).
inline constexpr double macroStrikeWarpWavelengthMeters = 34'000.0;
inline constexpr double macroStrikeWarpAmplitudeMeters = 5'400.0;
inline constexpr double regionalStrikeWarpAmplitudeMeters = 720.0;
inline constexpr double macroThrustBeltWavelengthMeters = 19'500.0;
inline constexpr double secondaryThrustRidgeWavelengthMeters = 5'600.0;
inline constexpr double mesoThrustScarpWavelengthMeters = 1'150.0;
inline constexpr double macroRiftGrabenWavelengthMeters = 22'000.0;
inline constexpr double mesoRiftScarpWavelengthMeters = 1'650.0;
inline constexpr double macroStrikeSlipCorridorWavelengthMeters = 14'000.0;
inline constexpr double regionalSharedReliefWavelengthMeters = 2'600.0;
inline constexpr double mesoAlpineCragWavelengthMeters = 680.0;
inline constexpr double solidDuneMacroWavelengthMeters = 185.0;
inline constexpr double solidDuneRidgeWavelengthMeters = 60.0;
inline constexpr double solidDuneOutcropWavelengthMeters = 19.0;

// Zero-mean peak vertical relief amplitudes per landform family [m].
inline constexpr double maximumThrustMacroAmplitudeMeters = 1'180.0;
inline constexpr double maximumThrustSecondaryAmplitudeMeters = 290.0;
inline constexpr double maximumThrustScarpAmplitudeMeters = 52.0;
inline constexpr double maximumRiftMacroAmplitudeMeters = 1'020.0;
inline constexpr double maximumRiftScarpAmplitudeMeters = 64.0;
inline constexpr double maximumStrikeSlipAmplitudeMeters = 400.0;
inline constexpr double maximumRelictHighlandAmplitudeMeters = 620.0;
inline constexpr double maximumRelictBasinAmplitudeMeters = 450.0;
inline constexpr double baseSolidRegionalSwellAmplitudeMeters = 26.0;
inline constexpr double baseSolidCrustDuneAmplitudeMeters = 4.6;

// Liquid-fraction window over which solidified basaltic dunes attenuate smoothly to zero on active magma oceans.
inline constexpr double minimumMoltenAttenuationLiquidFraction = 0.02;
inline constexpr double maximumMoltenAttenuationLiquidFraction = 0.14;

// Physically bounded cantilevered 3D thrust-fault overhang geometry (passable above 1.75 m player clearance).
inline constexpr double minimumThrustOverhangIntensity = 0.25;
inline constexpr double minimumThrustOverhangDominantWeight = 0.58;
inline constexpr double maximumThrustOverhangWidthMeters = 14.0;
inline constexpr double minimumOverhangRoofThicknessMeters = 2.5;
inline constexpr double minimumOverhangOpeningMeters = 0.5;
inline constexpr double alongStrikeOverhangWavelengthMeters = 210.0;

// Zero-mean polar-balanced volcanic edifice & flexural moat shape parameters.
inline constexpr double volcanicCalderaToConeRadiusRatio = 0.22;
inline constexpr double volcanicCalderaDepthFactor = 0.42;
inline constexpr double volcanicMoatCenterRatio = 1.25;
inline constexpr double volcanicMoatHalfWidthRatio = 0.40;
inline constexpr double volcanicMoatOuterRatio = 1.65;
inline constexpr double volcanicMoatCompensationRatio = 0.3061475;

// Exact mean of terraced rift graben step profile g_0(t) on [0, 1] for exact zero-mean normalization.
inline constexpr double terracedRiftStepMeanValue = 0.5620;

// Smooth zero-mean ridge offset calibrated for 3D cubic-fade gradient noise sqrt(value^2 + 0.015) (mean = 0.2603).
inline constexpr double smoothRidgeNoiseCenterOffset = 0.2603;

} // namespace derivean::engine::tectonicRelief
