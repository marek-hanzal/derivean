#pragma once

namespace derivean::engine::surfaceExplorer {

// Locomotion rates from ancient/original's Player.cpp, in metres and seconds.
inline constexpr double walkMetersPerSecond = 4.6;
inline constexpr double sprintMetersPerSecond = 7.2;
inline constexpr double flightMetersPerSecond = 12.0;
inline constexpr double boostedFlightMetersPerSecond = 75.0;
inline constexpr double flightBoostHeightMeters = 1000.0;
inline constexpr double maximumFlightBoostScale = 3.5;
inline constexpr double eyeHeightMeters = 1.65;
// Four vertical voxel layers are a 25 cm walking step.
inline constexpr int maximumWalkingStepLayers = 4;
// Keep the eye away from the render near plane at a blocking face.
inline constexpr double wallApproachClearanceMeters = 0.25;
inline constexpr double jumpMetersPerSecond = 5.0;
inline constexpr double reanchorDistanceMeters = 4096.0;

} // namespace derivean::engine::surfaceExplorer
