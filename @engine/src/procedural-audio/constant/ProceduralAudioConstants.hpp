#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::proceduralAudio {

// Physical and digital signal processing constants for composite procedural audio synthesis (#721).
// References: Minnaert (1933); Jot & Chaigne (1991); van den Doel, Kry & Pai (2001); van den Doel (2005);
// Farnell (2010); Ribner & Roy (1982) (docs/credits.md).
inline constexpr std::uint32_t defaultAudioSampleRateHertz = 48'000U;
inline constexpr std::uint32_t minimumAudioSampleRateHertz = 16'000U;
inline constexpr std::uint32_t maximumAudioSampleRateHertz = 96'000U;
inline constexpr std::size_t audioStereoChannelCount = 2U;

inline constexpr std::size_t maximumActiveBubbleVoices = 28U;
inline constexpr std::size_t maximumActiveModalImpactVoices = 12U;
inline constexpr std::size_t maximumModalResonatorsPerImpact = 8U;
inline constexpr std::size_t maximumActiveShockWaveVoices = 4U;
inline constexpr std::size_t maximumShockWaveSegments = 16U;

inline constexpr std::size_t feedbackDelayNetworkChannelCount = 8U;
inline constexpr double earlyReflectionMaximumDelaySeconds = 0.48;
inline constexpr double reverbPreDelayMaximumSeconds = 0.14;

// Mutually prime delay lengths at 48 kHz (29.1 ms .. 78.5 ms) avoiding metallic comb periodicity (Jot & Chaigne 1991).
inline constexpr std::array<std::uint32_t, feedbackDelayNetworkChannelCount>
    feedbackDelayNetworkPrimeLengthsAtReferenceRate{
        1399U, 1667U, 1997U, 2347U, 2689U, 3049U, 3389U, 3769U,
};

// Minnaert (1933) and van den Doel (2005) gas-bubble resonance and damping physical constants.
inline constexpr double bubbleGasPolytropicExponent = 1.4;
inline constexpr double standardAtmosphericPressurePascals = 101'325.0;
inline constexpr double referenceLiquidDensityKilogramsPerCubicMeter = 1'000.0;
inline constexpr double vanDenDoelBubbleLinearDampingConstantMetersPerSecond = 0.13;
inline constexpr double vanDenDoelBubbleThermalDampingConstant = 0.0072;
inline constexpr double vanDenDoelBubblePitchChirpFactor = 0.11;
inline constexpr double minimumBubbleRadiusMeters = 0.00075;
inline constexpr double maximumBubbleRadiusMeters = 0.0095;

// Strouhal (1878) vortex-shedding dimensionless number for Aeolian wind tones around sharp terrain ridges/edges.
inline constexpr double strouhalVortexSheddingNumber = 0.20;
inline constexpr double referenceWindEdgeCharacteristicLengthMeters = 0.0065;

// Footstep stride cadence parameters for grounded exploration (walk ~4.6 m/s, sprint ~7.2 m/s).
inline constexpr double nominalStrideLengthMeters = 2.05;
inline constexpr double minimumStrideSpeedMetersPerSecond = 0.35;
inline constexpr double heelToToePushOffDelaySeconds = 0.088;

} // namespace derivean::engine::proceduralAudio
