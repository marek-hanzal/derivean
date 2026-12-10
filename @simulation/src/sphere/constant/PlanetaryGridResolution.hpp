#pragma once

#include <cstdint>

namespace derivean::simulation::sphere {

// Geodesic icosahedral subdivision levels for Spherical Centroidal Voronoi Tessellation grids
// (Du, Gunzburger & Ju 2003). Each bisection multiplies triangles and edges by 4 and yields
// N = 10 * 4^L + 2 Voronoi cells (12 pentagons and N - 12 hexagons).
inline constexpr std::uint32_t minimumPlanetarySubdivisionLevel = 1U;
inline constexpr std::uint32_t maximumPlanetarySubdivisionLevel = 7U;

// 42 cells (~3,527 km spacing on Earth) — coarse icosahedral grid for fast unit-test fixtures.
inline constexpr std::uint32_t coarsePostImpactSubdivisionLevel = 1U;

// 2,562 cells (~441 km spacing on Earth) — default interactive planetary generation grid.
inline constexpr std::uint32_t standardPlanetarySubdivisionLevel = 4U;

// 10,242 cells (~220 km spacing on Earth) — high-detail planetary generation grid.
inline constexpr std::uint32_t highDetailPlanetarySubdivisionLevel = 5U;

inline constexpr std::uint32_t defaultPlanetaryLloydRelaxationIterations = 16U;

[[nodiscard]] constexpr std::uint32_t computeIcosahedralCellCount(std::uint32_t subdivisionLevel) noexcept {
    return 10U * (1U << (2U * subdivisionLevel)) + 2U;
}

[[nodiscard]] constexpr std::uint32_t computeIcosahedralTriangleCount(std::uint32_t subdivisionLevel) noexcept {
    return 20U * (1U << (2U * subdivisionLevel));
}

[[nodiscard]] constexpr std::uint32_t computeIcosahedralEdgeCount(std::uint32_t subdivisionLevel) noexcept {
    return 30U * (1U << (2U * subdivisionLevel));
}

} // namespace derivean::simulation::sphere
