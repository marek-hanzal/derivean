#pragma once

namespace derivean::engine::predictiveStreaming {

inline constexpr double predictiveStreamingDefaultStationarySpeedMetersPerSecond = 0.5;
inline constexpr double predictiveStreamingDefaultCruiseSpeedMetersPerSecond = 120.0;
inline constexpr double predictiveStreamingDefaultForwardElongationMultiplier = 1.85;
inline constexpr double predictiveStreamingDefaultTrailingShrinkMultiplier = 0.40;
inline constexpr double predictiveStreamingDefaultLateralScaleMultiplier = 0.85;
inline constexpr double predictiveStreamingDefaultViewDirectionBlendWeight = 0.35;
inline constexpr double predictiveStreamingDefaultSafetyBubbleFraction = 0.25;
inline constexpr double predictiveStreamingMinimumRadiusMeters = 1.0e-3;
inline constexpr double predictiveStreamingDirectionEpsilon = 1.0e-8;
inline constexpr double predictiveStreamingMaximumSanitizedSpeedMetersPerSecond = 10000.0;

} // namespace derivean::engine::predictiveStreaming
