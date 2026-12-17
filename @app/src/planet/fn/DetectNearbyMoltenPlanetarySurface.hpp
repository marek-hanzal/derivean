#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::application {

// Checks whether the explorer's ground position or nearby planetary horizon (up to 100 km) contains any Voronoi
// cell hotter than solidusTemperatureKelvin, preventing stale magma-ocean ambient cooling uniforms from binding
// onto cold solid continents (for example after teleporting via Watch Impact to a fresh 2,200 K bolide crater).
[[nodiscard]] bool hasNearbyMoltenPlanetarySurface(const engine::surfaceExplorer::SurfaceRelief* relief,
                                                   const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                   double planetRadiusMeters, double solidusTemperatureKelvin) noexcept;

} // namespace derivean::application
