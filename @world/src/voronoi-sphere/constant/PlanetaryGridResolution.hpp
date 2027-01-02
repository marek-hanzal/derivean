#pragma once

#include <cstdint>

namespace derivean::world::voronoiSphere {

// Geodesic icosahedral subdivision levels for Spherical Centroidal Voronoi Tessellation grids
// (Du, Gunzburger & Ju 2003). Each bisection multiplies triangles and edges by 4 and yields
// N = 10 * 4^L + 2 Voronoi cells (12 pentagons and N - 12 hexagons):
//   L7 ->   163,842 cells (~56 km spacing, 327,680 triangles, 491,520 edges)
//   L8 ->   655,362 cells (~28 km spacing, 1,310,720 triangles, 1,966,080 edges)
//   L9 -> 2,621,442 cells (~14 km spacing, 5,242,880 triangles, 7,864,320 edges)
inline constexpr std::uint32_t minimumPlanetarySubdivisionLevel = 1U;
inline constexpr std::uint32_t maximumPlanetarySubdivisionLevel = 9U;

// 42 cells — coarse icosahedral grid for fast unit-test fixtures.
inline constexpr std::uint32_t fixturePlanetarySubdivisionLevel = 1U;

// 642 cells — fast low-detail planetary grid preset.
inline constexpr std::uint32_t coarsePlanetarySubdivisionLevel = 3U;

// 2,562 cells — default planetary grid preset.
inline constexpr std::uint32_t standardPlanetarySubdivisionLevel = 4U;

// 10,242 cells — high-detail planetary grid preset (~224 km spacing).
inline constexpr std::uint32_t highDetailPlanetarySubdivisionLevel = 5U;

// 40,962 cells — default planetary grid preset (~112 km spacing, resolving lithospheric flexure & narrow arcs).
inline constexpr std::uint32_t ultraDetailPlanetarySubdivisionLevel = 6U;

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

} // namespace derivean::world::voronoiSphere
