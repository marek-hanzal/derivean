#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::engine::surfaceSession {

// Checks whether the authoritative planetary surface directly beneath or within 100 km of the 3D surface explorer
// exceeds solidusTemperatureKelvin (so ambient molten glow only attaches near genuinely molten surfaces).
[[nodiscard]] bool hasNearbyMoltenPlanetarySurface(const surfaceExplorer::SurfaceRelief* relief,
                                                   const surfaceExplorer::SurfaceExplorer& explorer,
                                                   double planetRadiusMeters, double solidusTemperatureKelvin) noexcept;

} // namespace derivean::engine::surfaceSession
