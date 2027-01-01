#pragma once

#include <cstdint>

namespace derivean::engine::surfaceInspection {

// Default and hard upper ray reach [m] for click-to-inspect queries (covers distant 35 km silhouettes).
inline constexpr double defaultSurfaceInspectionMaximumDistanceMeters = 50'000.0;
inline constexpr double absoluteSurfaceInspectionMaximumDistanceMeters = 250'000.0;

// Mesh level-of-detail band handoff radii [m] mirrored from @terrain sparse-sdf constants (Band A raymarch cutout at
// 135 m, Band B clipmap rings 0..6 with 384 m spacing covering a 24,576 m half extent). @terrain static_asserts parity.
inline constexpr double surfaceInspectionBandAMaximumDistanceMeters = 135.0;
inline constexpr double surfaceInspectionBandBMaximumDistanceMeters = 24'576.0;

// Adaptive raymarch policy: steps scale with range and vertical clearance, then bisection refines the bracket.
// 24 bisection iterations shrink a 150 m bracket below 1e-5 m, so hits are sub-millimeter along the ray.
inline constexpr double surfaceInspectionMinimumStartDistanceMeters = 0.25;
inline constexpr double surfaceInspectionMinimumStepFloorMeters = 0.25;
inline constexpr double surfaceInspectionMinimumStepRangeRatio = 0.002;
inline constexpr double surfaceInspectionMinimumStepCeilingMeters = 40.0;
inline constexpr double surfaceInspectionMaximumStepFloorMeters = 1.0;
inline constexpr double surfaceInspectionMaximumStepRangeRatio = 0.008;
inline constexpr double surfaceInspectionMaximumStepCeilingMeters = 150.0;
inline constexpr double surfaceInspectionClearanceStepFraction = 0.30;
inline constexpr int surfaceInspectionMaximumRaymarchSteps = 6'000;
inline constexpr int surfaceInspectionBisectionIterations = 24;

// Finite-difference half span [m] for surface normals and curvature: grows with range like the rendered filter.
inline constexpr double surfaceInspectionNormalMinimumSpanMeters = 0.5;
inline constexpr double surfaceInspectionNormalRangeRatio = 0.002;
inline constexpr double surfaceInspectionNormalMaximumSpanMeters = 48.0;

// Seconds per gigayear (Julian year 365.25 d) for the human-facing planetary age readout.
inline constexpr double secondsPerGigayear = 3.15576e16;

} // namespace derivean::engine::surfaceInspection
