#pragma once

namespace derivean::engine::surfaceExplorer {

inline constexpr double walkMetersPerSecond = 4.6;
inline constexpr double sprintMetersPerSecond = 7.2;
inline constexpr double flightMetersPerSecond = 12.0;
inline constexpr double boostedFlightMetersPerSecond = 75.0;
inline constexpr double flightBoostHeightMeters = 1000.0;
inline constexpr double maximumFlightBoostScale = 64.0;
inline constexpr double eyeHeightMeters = 1.65;
// Three vertical voxel layers climb steps up to 0.375 meters while taller ledges drop under gravity.
inline constexpr int maximumWalkingStepLayers = 3;
inline constexpr double jumpMetersPerSecond = 5.0;
inline constexpr double reanchorDistanceMeters = 4096.0;
inline constexpr double defaultPlanetReferenceRadiusMeters = 6'371'000.0;
// Allows soaring high above the planet while staying well within the 4,194 kilometer horizon chart.
inline constexpr double maximumSurfaceAltitudeMeters = 600'000.0;

// Grounded and airborne horizontal movement response constants.
inline constexpr double groundAccelerationTimeConstantSeconds = 0.065;
inline constexpr double groundDecelerationTimeConstantSeconds = 0.055;
inline constexpr double airSteeringTimeConstantSeconds = 0.30;
inline constexpr double airDragTimeConstantSeconds = 0.90;
inline constexpr double horizontalStopSpeedMetersPerSecond = 0.02;

// Visual-only vertical eye smoothing across discrete voxel stair steps.
inline constexpr double minimumStepSmoothingDeltaMeters = 0.002;
inline constexpr double maximumStepSmoothingTriggerMeters = 0.55;
inline constexpr double maximumStepSmoothingOffsetMeters = 0.50;
inline constexpr double stepSmoothingTimeConstantSeconds = 0.105;
inline constexpr double stepSmoothingStopMeters = 1.0e-4;

// Visual-only critically damped landing knee-compression spring parameters.
inline constexpr double minimumLandingDipImpactSpeedMetersPerSecond = 1.5;
inline constexpr double landingDipHalfSaturationSpeedMetersPerSecond = 7.5;
inline constexpr double maximumLandingDipMeters = 0.40;
inline constexpr double landingDipNaturalFrequencyRadiansPerSecond = 16.0;
inline constexpr double landingDipStopMeters = 1.0e-4;
inline constexpr double landingDipStopVelocityMetersPerSecond = 1.0e-3;

// Safety margins preventing visual camera offsets from clipping into overhang ceilings or the floor.
inline constexpr double eyeCeilingClearanceMeters = 0.10;
inline constexpr double minimumEyeClearanceAboveFloorMeters = 0.90;
inline constexpr double maximumTotalVisualEyeDropMeters = eyeHeightMeters - minimumEyeClearanceAboveFloorMeters;

} // namespace derivean::engine::surfaceExplorer
