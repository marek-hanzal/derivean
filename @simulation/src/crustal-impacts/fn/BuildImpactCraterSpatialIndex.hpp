#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Computes per-band equal-angle cube-sphere tile resolutions so minimum tile width everywhere on the sphere
// exceeds 2.15 * maximum ejecta radius for each mesoscale octave (guaranteeing exact 2x2 interior stencil).
[[nodiscard]] std::array<std::uint32_t, mesoscaleBandCount> computeMesoscaleBandGridResolutions(
    double planetRadiusMeters) noexcept;

// Builds the derived Voronoi-cell acceleration index for O(1) exact macro and mesoscale crater queries.
[[nodiscard]] ImpactCraterSpatialIndex buildImpactCraterSpatialIndex(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
    const ImpactCraterCatalog& catalog);

} // namespace derivean::simulation::crustalImpacts
