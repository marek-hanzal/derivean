#pragma once

#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <cstdint>

namespace derivean::engine::planetRun {

inline constexpr std::uint32_t defaultRadialLayerCount = 8U;

[[nodiscard]] constexpr std::uint32_t minimumSubdivisionLevel() noexcept {
    return world::voronoiSphere::minimumPlanetarySubdivisionLevel;
}

[[nodiscard]] constexpr std::uint32_t maximumSubdivisionLevel() noexcept {
    return world::voronoiSphere::highDetailPlanetarySubdivisionLevel;
}

} // namespace derivean::engine::planetRun
