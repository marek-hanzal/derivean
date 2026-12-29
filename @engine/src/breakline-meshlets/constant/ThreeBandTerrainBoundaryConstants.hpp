#pragma once

namespace derivean::engine::threeBandTerrain {

// Single canonical owner of the three-band terrain transition distances in meters:
// Band A (0..3,072 m) -> Band B (3,072..65,536 m) -> Band C (65,536..262,144 m).
// Verified by static_assert against surfaceVolumetricTerrain::volumetricTerrainCutoffRadiusMeters in render and tests.
inline constexpr double canonicalBandAMaximumDistanceMeters = 3'072.0;
inline constexpr double canonicalBandBNearTransitionEndMeters = 3'872.0;
inline constexpr double canonicalBandBFarTransitionStartMeters = 59'536.0;
inline constexpr double canonicalBandBMaximumDistanceMeters = 65'536.0;
inline constexpr double canonicalBandCInnerHalfExtentMeters = canonicalBandBMaximumDistanceMeters;
inline constexpr double canonicalBandCOuterHalfExtentMeters = 262'144.0;

} // namespace derivean::engine::threeBandTerrain
