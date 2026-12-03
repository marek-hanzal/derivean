#include "grid/fn/IcoGrid.hpp"

#include <algorithm>
#include <array>

namespace derivean::grid {
namespace {

// Barycentric coordinates of unit direction `dir` on spherical triangle (a, b, c) via signed
// determinants det(dir, v_{i+1}, v_{i+2}) = dot(dir, cross(v_{i+1}, v_{i+2})).
std::array<double, 3> triWeights(geometry::Vec3 dir, geometry::Vec3 a, geometry::Vec3 b, geometry::Vec3 c) {
    return {dot(dir, cross(b, c)), dot(dir, cross(c, a)), dot(dir, cross(a, b))};
}

} // namespace

int32_t locateCellUnit(const IcoGrid& grid, geometry::Vec3 u, int32_t hint) {
    int32_t cur = hint;
    double best = -2.0;
    if (cur >= 0 && cur < grid.cells) {
        best = dot(u, grid.centre[size_t(cur)]);
    } else {
        // Seed from coarse vertices (level 2 has 162 vertices; level 0 has 12) for fast O(level) convergence.
        const int32_t seeds = std::min<int32_t>(grid.cells, 162);
        cur = 0;
        best = dot(u, grid.centre[0]);
        for (int32_t i = 1; i < seeds; ++i) {
            const double d = dot(u, grid.centre[size_t(i)]);
            if (d > best) best = d, cur = i;
        }
    }
    for (;;) {
        int32_t next = cur;
        const uint8_t deg = grid.degree[size_t(cur)];
        const auto& nbs = grid.neighbors[size_t(cur)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = nbs[k];
            const double d = dot(u, grid.centre[size_t(nb)]);
            if (d > best) best = d, next = nb;
        }
        if (next == cur) return cur;
        cur = next;
    }
}

int32_t locateCell(const IcoGrid& grid, geometry::Vec3 dir, int32_t hint) {
    return locateCellUnit(grid, normalized(dir), hint);
}

TriangleSample locateTriangleUnit(const IcoGrid& grid, geometry::Vec3 u, int32_t hint,
                                  int32_t* faceOut, int32_t lastCoarseFace) {
    if (lastCoarseFace >= 0 && size_t(lastCoarseFace) < grid.triangles.size()) {
        const auto& f = grid.triangles[size_t(lastCoarseFace)].v;
        const auto w = triWeights(u, grid.centre[size_t(f[0])], grid.centre[size_t(f[1])], grid.centre[size_t(f[2])]);
        if (w[0] > 0.0 && w[1] > 0.0 && w[2] > 0.0) {
            if (faceOut) *faceOut = lastCoarseFace;
            const double sum = w[0] + w[1] + w[2];
            return {f, {w[0] / sum, w[1] / sum, w[2] / sum}};
        }
    }
    const int32_t c = locateCellUnit(grid, u, hint);
    const uint8_t deg = grid.degree[size_t(c)];
    const auto& nbs = grid.neighbors[size_t(c)];
    const geometry::Vec3 vc = grid.centre[size_t(c)];

    // Check the `deg` CCW primal triangles around `c`: (c, nbs[k], nbs[(k+1)%deg]).
    // Pick the one with largest minimum signed weight (early-exit on strict interior containment).
    int bestK = 0;
    double bestMin = -1e30;
    std::array<double, 3> bestW{1.0, 0.0, 0.0};
    for (uint8_t k = 0; k < deg; ++k) {
        const int32_t b = nbs[k], a = nbs[(k + 1) % deg];
        // Note: neighbors are stored CCW around c, so (c, b, a) has outward CCW winding!
        const geometry::Vec3 vb = grid.centre[size_t(b)], va = grid.centre[size_t(a)];
        const auto w = triWeights(u, vc, vb, va);
        const double m = std::min({w[0], w[1], w[2]});
        if (m > bestMin) {
            bestMin = m;
            bestK = k;
            bestW = w;
            if (m > 0.0) break;
        }
    }
    const int32_t b = nbs[size_t(bestK)], a = nbs[size_t((bestK + 1) % deg)];
    if (faceOut) {
        const auto& edge = grid.edges[size_t(grid.cellEdges[size_t(c)][size_t(bestK)])];
        const auto& tv = grid.triangles[size_t(edge.triA)].v;
        *faceOut = (tv[0] == a || tv[1] == a || tv[2] == a) ? edge.triA : edge.triB;
    }
    const double w0 = std::max(0.0, bestW[0]), w1 = std::max(0.0, bestW[1]), w2 = std::max(0.0, bestW[2]);
    const double sum = w0 + w1 + w2;
    if (sum <= 0) return {{c, b, a}, {1.0, 0.0, 0.0}};
    return {{c, b, a}, {w0 / sum, w1 / sum, w2 / sum}};
}

TriangleSample locateTriangle(const IcoGrid& grid, geometry::Vec3 dir, int32_t hint, int32_t* faceOut) {
    return locateTriangleUnit(grid, normalized(dir), hint, faceOut, -1);
}

} // namespace derivean::grid
