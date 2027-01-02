#pragma once

#include <cstdint>

namespace derivean::engine::surfaceOcclusion {

// Sphere-tracing geometry and wake-shelter constants for 3D signed-distance wind and acoustic occlusion probes (#708).
// Wake shelter recovery follows an exponential leeward mixing-layer model behind terrain windbreaks (Farnell 2010).
inline constexpr double defaultUpwindProbeRangeMeters = 28.0;
inline constexpr double defaultUpwindElevatedProbePitchRadians = 0.24;
inline constexpr double defaultEnclosureProbeRangeMeters = 24.0;
inline constexpr double defaultOverheadProbeRangeMeters = 24.0;
inline constexpr double signedDistanceRayStartOffsetMeters = 0.16;
inline constexpr double signedDistanceSurfaceHitThresholdMeters = 0.06;
inline constexpr double signedDistanceMinimumAdvanceStepMeters = 0.08;
inline constexpr double signedDistanceHeightfieldLipschitzScale = 0.7071067811865475;
inline constexpr std::uint32_t signedDistanceMaximumSphereTraceSteps = 44U;
inline constexpr std::uint32_t signedDistanceMaximumFarFieldReliefSteps = 4U;

// Turbulent recirculating wake eddy floor behind a solid windbreak (never snaps discontinuously to zero).
inline constexpr double minimumLeewardWindRetentionFraction = 0.08;
inline constexpr double windShadowRecoveryLengthMeters = 12.0;
inline constexpr double overheadDryShelterClearanceMeters = 12.0;
inline constexpr double enclosureProximityReferenceMeters = 18.0;
inline constexpr double minimumAtmosphericWindPressureScale = 1.0e-4;

} // namespace derivean::engine::surfaceOcclusion
