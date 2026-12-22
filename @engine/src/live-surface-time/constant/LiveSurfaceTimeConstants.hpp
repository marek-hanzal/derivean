#pragma once

namespace derivean::engine::liveSurfaceTime {

// Shared Day-Time thermal cooling invalidation cadence and observer spatial simulation horizon.
inline constexpr double liveSurfaceThermalCoolingBucketSeconds = 1.5;
inline constexpr double liveSurfaceVisibleIncandescenceThresholdKelvin = 580.0;
inline constexpr double liveSurfaceThermalInvalidationHysteresisKelvin = 40.0;
inline constexpr double liveSurfaceObserverSimulationRangeMeters = 250'000.0;

} // namespace derivean::engine::liveSurfaceTime
