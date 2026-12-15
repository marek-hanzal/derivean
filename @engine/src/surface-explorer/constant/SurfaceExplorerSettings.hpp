#pragma once

namespace derivean::engine::surfaceExplorer {

inline constexpr double walkMetersPerSecond = 4.6;
inline constexpr double sprintMetersPerSecond = 7.2;
inline constexpr double flightMetersPerSecond = 12.0;
inline constexpr double boostedFlightMetersPerSecond = 75.0;
inline constexpr double flightBoostHeightMeters = 1000.0;
inline constexpr double maximumFlightBoostScale = 64.0;
inline constexpr double eyeHeightMeters = 1.65;
// Two vertical voxel layers are a 25 cm walking step.
inline constexpr int maximumWalkingStepLayers = 2;
inline constexpr double jumpMetersPerSecond = 5.0;
inline constexpr double reanchorDistanceMeters = 4096.0;
inline constexpr double defaultPlanetReferenceRadiusMeters = 6'371'000.0;
// Allows soaring high above the planet while staying well within the 4,194 km horizon chart.
inline constexpr double maximumSurfaceAltitudeMeters = 600'000.0;

} // namespace derivean::engine::surfaceExplorer
