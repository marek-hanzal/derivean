#pragma once

namespace derivean::engine::globe {

// Radius of the reference sphere in orbital view coordinates.
inline constexpr float orbitalGlobeRenderRadius = 10.0f;
inline constexpr float orbitalGlobeNearPlaneDistanceUnits = 0.08f;
inline constexpr float minimumOrbitalGlobeCameraDistanceUnits = 11.8f;
inline constexpr float maximumOrbitalGlobeCameraDistanceUnits = 65.0f;

} // namespace derivean::engine::globe
