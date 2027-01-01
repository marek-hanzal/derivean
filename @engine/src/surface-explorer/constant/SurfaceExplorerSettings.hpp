#pragma once

#include "surface-chart/constant/SurfaceChartResolution.hpp"

#include <numbers>

namespace derivean::engine::surfaceExplorer {

inline constexpr double walkMetersPerSecond = 4.6;
inline constexpr double sprintMetersPerSecond = 7.2;
inline constexpr double flightMetersPerSecond = 24.0;
inline constexpr double flightAccelerationBoostMultiplier = 2.5;
inline constexpr double flightVelocityTimeConstantSeconds = 0.14;
inline constexpr double flightStopSpeedMetersPerSecond = 0.05;
inline constexpr double flightMinimumGroundClearanceMeters = 2.0;
inline constexpr double maximumFlightSubstepSeconds = 0.05;
inline constexpr double eyeHeightMeters = 1.65;
// Single owner of the 3D surface camera vertical field of view shared by the renderer projection, screen-ray
// unprojection, and projected inspection pins.
inline constexpr double surfaceCameraVerticalFieldOfViewRadians = 62.0 * std::numbers::pi / 180.0;
// Physical maximum stair climb height [meters]. Derives layer count from surfaceCellsPerMeter so 0.25 m voxels
// climb 1 layer (0.25 m) and 0.125 m voxels climb 3 layers (0.375 m) while taller ledges drop under gravity.
inline constexpr double maximumWalkingStepHeightMeters = 0.375;

[[nodiscard]] constexpr int computeMaximumWalkingStepLayers(int cellsPerMeter) noexcept {
    const int scaledLayers =
        static_cast<int>(maximumWalkingStepHeightMeters * static_cast<double>(cellsPerMeter) + 1.0e-9);
    return scaledLayers > 0 ? scaledLayers : 1;
}

inline constexpr int maximumWalkingStepLayers = computeMaximumWalkingStepLayers(surfaceCellsPerMeter);
static_assert(maximumWalkingStepLayers >= 1);
static_assert(static_cast<double>(maximumWalkingStepLayers) * surfaceVoxelSizeMeters <=
              maximumWalkingStepHeightMeters + 1.0e-9);
static_assert(static_cast<double>(maximumWalkingStepLayers) * surfaceVoxelSizeMeters >= 0.25 - 1.0e-9);
static_assert(computeMaximumWalkingStepLayers(4) == 1);
static_assert(computeMaximumWalkingStepLayers(8) == 3);
inline constexpr double jumpMetersPerSecond = 5.0;
inline constexpr double reanchorDistanceMeters = 16384.0;
inline constexpr double chartReanchorHysteresisRatio = 0.25;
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
