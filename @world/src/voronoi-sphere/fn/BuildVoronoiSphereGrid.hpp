#pragma once

#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::world::voronoiSphere {

// Estimates total heap + struct memory footprint (in bytes) of a constructed VoronoiSphereGrid.
[[nodiscard]] std::size_t estimateVoronoiSphereGridMemoryBytes(const VoronoiSphereGrid& grid) noexcept;

// Builds a Spherical Centroidal Voronoi Tessellation at an exact geodesic icosahedral subdivision level
// (e.g. level 1 -> 42 cells, level 3 -> 642 cells, level 4 -> 2,562 cells, level 5 -> 10,242 cells).
[[nodiscard]] VoronoiSphereGrid buildVoronoiSphereGridForSubdivisionLevel(
    std::uint32_t subdivisionLevel, double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations = defaultPlanetaryLloydRelaxationIterations);

// Acquires a cached, immutable shared Spherical Centroidal Voronoi Tessellation without copying topology tables.
[[nodiscard]] std::shared_ptr<const VoronoiSphereGrid> acquireSharedVoronoiSphereGridForSubdivisionLevel(
    std::uint32_t subdivisionLevel, double planetRadiusMeters,
    std::uint32_t lloydRelaxationIterations = defaultPlanetaryLloydRelaxationIterations);

} // namespace derivean::world::voronoiSphere
