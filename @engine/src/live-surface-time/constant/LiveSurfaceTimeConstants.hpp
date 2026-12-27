#pragma once

namespace derivean::engine::liveSurfaceTime {

// Shared Day-Time thermal cooling invalidation cadence and observer spatial simulation horizon.
inline constexpr double liveSurfaceThermalCoolingBucketSeconds = 1.5;
inline constexpr double liveSurfaceVisibleIncandescenceThresholdKelvin = 580.0;
inline constexpr double liveSurfaceThermalInvalidationHysteresisKelvin = 40.0;
inline constexpr double liveSurfaceObserverSimulationRangeMeters = 250'000.0;
// Clock jump threshold separating continuous short Day-Time stepping from medium intra-Day-Time time jumps.
inline constexpr double liveSurfaceTransientClockJumpThresholdSeconds = 120.0;
// Geological epoch jump threshold (1 kyr in Julian seconds = 1000 * 31,557,600 s): beyond this span or across a
// committed Deep-Time step, macro topography and plate motion supersede sub-meter Day-Time surface scars and tiles.
inline constexpr double geologicalEpochResetThresholdSeconds = 1'000.0 * 31'557'600.0;

} // namespace derivean::engine::liveSurfaceTime
