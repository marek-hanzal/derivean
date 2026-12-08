#pragma once

#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetContinuousSample.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Seam-free C0-continuous Delaunay barycentric interpolation of authoritative planetary fields.
PlanetContinuousSample samplePlanetContinuousAtDirection(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection
) noexcept;

// Coherent O(1) continuous sampling seeded from a reusable Delaunay triangle hint.
PlanetContinuousSample samplePlanetContinuousWithHint(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection,
    std::uint32_t& hintTriangleIndex
) noexcept;

} // namespace derivean::simulation::planet
