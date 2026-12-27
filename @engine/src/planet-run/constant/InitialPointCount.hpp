#pragma once

#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <cstdint>

namespace derivean::engine::planetRun {

[[nodiscard]] constexpr std::uint32_t minimumSubdivisionLevel() noexcept {
    return world::voronoiSphere::minimumPlanetarySubdivisionLevel;
}

[[nodiscard]] constexpr std::uint32_t maximumSubdivisionLevel() noexcept {
    return world::voronoiSphere::maximumPlanetarySubdivisionLevel;
}

} // namespace derivean::engine::planetRun
