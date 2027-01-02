#pragma once

#include <cstdint>
#include <numbers>

namespace derivean::engine::surfaceAcoustics {

// Physical constants for 3D signed-distance acoustic ray-tracing, Eyring reverberation, air absorption, and Doppler
// propagation (#809). References: Eyring (1930); Allen & Berkley (1979); Bass et al. (1995); Schissler & Manocha
// (2016); Kuttruff (2017) (docs/credits.md).
inline constexpr double adiabaticIndexDryAir = 1.4;
inline constexpr double specificGasConstantDryAirJoulesPerKilogramKelvin = 287.05;
inline constexpr double standardReferenceTemperatureKelvin = 293.15;
inline constexpr double standardSeaLevelSpeedOfSoundMetersPerSecond = 343.204;
inline constexpr double minimumSpeedOfSoundMetersPerSecond = 120.0;
inline constexpr double maximumSpeedOfSoundMetersPerSecond = 900.0;

// Eyring-Kuttruff reverberation constant: 24 * ln(10) / 4 = 6 * ln(10) when parameterized by mean free path l = 4V/S.
inline constexpr double eyringMeanFreePathNumerator = 6.0 * std::numbers::ln10;

// Reference atmospheric sound-intensity attenuation coefficients m [1/m] at 293.15 K, 50% relative humidity
// (Bass et al. 1995 / ISO 9613-1): ~1.13 dB/km at 250 Hz and ~29.6 dB/km at 4000 Hz.
inline constexpr double atmosphericIntensityAbsorptionLowFrequencyPerMeter = 2.60e-4;
inline constexpr double atmosphericIntensityAbsorptionHighFrequencyPerMeter = 6.82e-3;

inline constexpr std::uint32_t minimumAcousticRayCount = 16U;
inline constexpr std::uint32_t defaultAcousticRayCount = 24U;
inline constexpr std::uint32_t maximumAcousticRayCount = 32U;
inline constexpr std::uint32_t maximumAcousticEarlyReflectionTaps = 16U;
inline constexpr double defaultAcousticRayMaximumDistanceMeters = 72.0;
inline constexpr double minimumEarlyReflectionDistanceMeters = 0.35;
inline constexpr double minimumAcousticReverberationTimeSeconds = 0.04;
inline constexpr double maximumAcousticReverberationTimeSeconds = 10.0;

inline constexpr double minimumDopplerPitchRatio = 0.25;
inline constexpr double maximumDopplerPitchRatio = 4.0;
inline constexpr double dopplerSingularityMachMargin = 0.02;

} // namespace derivean::engine::surfaceAcoustics
