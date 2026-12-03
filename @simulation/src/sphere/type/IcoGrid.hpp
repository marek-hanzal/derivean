#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::sim {

// Dual edge between two neighbouring Voronoi cells on the subdivided icosahedron. Because the
// primal triangles are acute everywhere on the sphere, the geodesic segment joining `left` and
// `right` is strictly orthogonal to the dual Voronoi edge between `triA` and `triB`.
struct IcoEdge {
    int32_t left{};
    int32_t right{};
    int32_t triA{};
    int32_t triB{};
    double length{};     // m, arc length of the Voronoi edge (between triA and triB circumcentres)
    double distance{};   // m, geodesic distance between centre[left] and centre[right]
    double weight{};     // length / distance, orthogonal finite-volume conductance
    geometry::Vec3 normal;         // unit tangent at midpoint pointing from left to right
};

// Primal spherical triangle (CCW seen from outside the sphere). Its circumcentre is a Voronoi vertex.
struct IcoTriangle {
    std::array<int32_t, 3> v{};
    geometry::Vec3 circumcentre;   // unit Vec3 on S²
};

// Barycentric sample on the primal triangulation: C⁰ continuous across the entire sphere with no seams.
struct TriangleSample {
    std::array<int32_t, 3> v{};
    std::array<double, 3> w{};
};

// Icosahedral dual Voronoi grid on the sphere of PlanetRadius.
// Level L has 10 * 4^L + 2 cells (12 pentagons at indices 0..11, hexagons everywhere else),
// 30 * 4^L orthogonal dual edges, and 20 * 4^L primal spherical triangles.
struct IcoGrid {
    int level{};
    int32_t cells{};
    double meanSpacing{};                              // m, sqrt(4πR² / cells)
    std::vector<geometry::Vec3> centre;                          // unit Vec3 per cell
    std::vector<double> area;                          // m², exact spherical Voronoi area (Σ = 4πR²)
    std::vector<double> radius;                        // m, sqrt(area / π)
    std::vector<uint8_t> degree;                       // 5 (indices 0..11) or 6
    std::vector<std::array<int32_t, 6>> neighbors;     // CCW neighbour cells; slot 5 is -1 for pentagons
    std::vector<std::array<int32_t, 6>> cellEdges;     // matching edge index into `edges`
    std::vector<IcoEdge> edges;
    std::vector<IcoTriangle> triangles;
    std::vector<std::array<geometry::Vec3, 6>> slopeWeights;      // tangent slope per metre of relative elevation, in neighbour order
};

} // namespace derivean::sim
