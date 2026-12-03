#include "grid/fn/IcoGrid.hpp"

#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <numbers>
#include <unordered_map>

namespace derivean::grid {
namespace {

uint64_t edgeKey(int32_t a, int32_t b) {
    const uint32_t lo = uint32_t(std::min(a, b)), hi = uint32_t(std::max(a, b));
    return (uint64_t(lo) << 32) | uint64_t(hi);
}

// Spherical circumcentre of an oriented CCW triangle (a, b, c) on the unit sphere:
// the unit vector along (b - a) × (c - a) is equidistant from a, b and c on S².
geometry::Vec3 circumcentreOf(geometry::Vec3 a, geometry::Vec3 b, geometry::Vec3 c) {
    geometry::Vec3 n = cross(b - a, c - a);
    if (dot(n, a) < 0) n = -n;
    return normalized(n);
}

void buildBaseIcosahedron(std::vector<geometry::Vec3>& vertices, std::vector<std::array<int32_t, 3>>& faces) {
    const double phi = 0.5 * (1.0 + std::sqrt(5.0));
    const double raw[12][3] = {
        {-1,  phi,  0}, { 1,  phi,  0}, {-1, -phi,  0}, { 1, -phi,  0},
        { 0, -1,  phi}, { 0,  1,  phi}, { 0, -1, -phi}, { 0,  1, -phi},
        { phi,  0, -1}, { phi,  0,  1}, {-phi,  0, -1}, {-phi,  0,  1},
    };
    vertices.resize(12);
    for (int i = 0; i < 12; ++i) vertices[size_t(i)] = geometry::normalized({raw[i][0], raw[i][1], raw[i][2]});

    const int32_t rawFaces[20][3] = {
        {0, 11, 5},  {0, 5, 1},   {0, 1, 7},   {0, 7, 10},  {0, 10, 11},
        {1, 5, 9},   {5, 11, 4},  {11, 10, 2}, {10, 7, 6},  {7, 1, 8},
        {3, 9, 4},   {3, 4, 2},   {3, 2, 6},   {3, 6, 8},   {3, 8, 9},
        {4, 9, 5},   {2, 4, 11},  {6, 2, 10},  {8, 6, 7},   {9, 8, 1},
    };
    faces.resize(20);
    for (int f = 0; f < 20; ++f) {
        std::array<int32_t, 3> tri{rawFaces[f][0], rawFaces[f][1], rawFaces[f][2]};
        // Ensure strictly outward CCW winding: dot(cross(v1 - v0, v2 - v0), v0) > 0.
        const geometry::Vec3 a = vertices[size_t(tri[0])], b = vertices[size_t(tri[1])], c = vertices[size_t(tri[2])];
        if (dot(cross(b - a, c - a), a) < 0) std::swap(tri[1], tri[2]);
        faces[size_t(f)] = tri;
    }
}

void subdivideOnce(std::vector<geometry::Vec3>& vertices, std::vector<std::array<int32_t, 3>>& faces) {
    std::unordered_map<uint64_t, int32_t> midpoint;
    midpoint.reserve(faces.size() * 2);
    const auto split = [&](int32_t a, int32_t b) -> int32_t {
        const uint64_t key = edgeKey(a, b);
        const auto [it, inserted] = midpoint.emplace(key, int32_t(vertices.size()));
        if (inserted) vertices.push_back(normalized(vertices[size_t(a)] + vertices[size_t(b)]));
        return it->second;
    };
    std::vector<std::array<int32_t, 3>> next;
    next.reserve(faces.size() * 4);
    for (const auto& f : faces) {
        const int32_t m01 = split(f[0], f[1]);
        const int32_t m12 = split(f[1], f[2]);
        const int32_t m20 = split(f[2], f[0]);
        next.push_back({f[0], m01, m20});
        next.push_back({f[1], m12, m01});
        next.push_back({f[2], m20, m12});
        next.push_back({m01, m12, m20});
    }
    faces = std::move(next);
}

void buildSlopeWeights(IcoGrid& grid) {
    grid.slopeWeights.resize(size_t(grid.cells));
    std::vector<double> triangleArea(size_t(grid.cells), 0.0);
    for (const auto& triangle : grid.triangles) {
        const auto [a, b, c] = triangle.v;
        const geometry::Vec3 ab = grid.centre[b] - grid.centre[a];
        const geometry::Vec3 ac = grid.centre[c] - grid.centre[a];
        const geometry::Vec3 normal = cross(ab, ac);
        const double areaSquared = dot(normal, normal);
        if (areaSquared < 1.0e-18) continue;
        const double area = std::sqrt(areaSquared);
        const double scale = area / (areaSquared * geometry::PlanetRadius);
        const geometry::Vec3 slopeB = cross(ac, normal) * scale;
        const geometry::Vec3 slopeC = cross(normal, ab) * scale;
        const std::array<geometry::Vec3, 3> basis{-slopeB - slopeC, slopeB, slopeC};

        // The triangle shape gradients sum to zero. Store only the two
        // neighbours at each vertex and multiply them by relative heights.
        for (int k = 0; k < 3; ++k) {
            const int cell = triangle.v[k];
            triangleArea[cell] += area;
            const auto& neighbors = grid.neighbors[cell];
            for (int offset = 1; offset < 3; ++offset) {
                const int other = (k + offset) % 3;
                const auto slot = std::find(neighbors.begin(), neighbors.end(), triangle.v[other]);
                assert(slot != neighbors.end());
                auto& weight = grid.slopeWeights[cell][slot - neighbors.begin()];
                weight = weight + basis[other];
            }
        }
    }
    for (int i = 0; i < grid.cells; ++i) {
        if (triangleArea[i] <= 0.0) continue;
        const double inverseArea = 1.0 / triangleArea[i];
        const geometry::Vec3 radial = grid.centre[i];
        for (geometry::Vec3& basis : grid.slopeWeights[i]) {
            const geometry::Vec3 weight = basis * inverseArea;
            basis = weight - radial * dot(weight, radial);
        }
    }
}

} // namespace

IcoGrid makeIcoGrid(int level) {
    assert(level >= 0 && level <= 7);
    IcoGrid grid;
    grid.level = level;

    std::vector<std::array<int32_t, 3>> faces;
    buildBaseIcosahedron(grid.centre, faces);
    for (int l = 0; l < level; ++l) subdivideOnce(grid.centre, faces);

    const int32_t n = int32_t(grid.centre.size());
    grid.cells = n;
    grid.meanSpacing = std::sqrt(4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius / double(n));

    grid.triangles.resize(faces.size());
    for (size_t t = 0; t < faces.size(); ++t) {
        const auto& f = faces[t];
        grid.triangles[t] = {f, circumcentreOf(grid.centre[size_t(f[0])], grid.centre[size_t(f[1])], grid.centre[size_t(f[2])])};
    }

    struct HalfAdj { int32_t left{-1}, right{-1}, triA{-1}, triB{-1}; };
    std::unordered_map<uint64_t, int32_t> edgeOf;
    edgeOf.reserve(faces.size() * 2);
    std::vector<HalfAdj> rawEdges;
    rawEdges.reserve(faces.size() * 3 / 2);

    std::vector<std::array<int32_t, 6>> incTris(static_cast<size_t>(n));
    std::vector<uint8_t> incCount(static_cast<size_t>(n), 0);
    for (int32_t t = 0; t < int32_t(faces.size()); ++t) {
        const auto& f = faces[size_t(t)];
        for (int k = 0; k < 3; ++k) {
            const int32_t a = f[size_t(k)], b = f[size_t((k + 1) % 3)];
            incTris[size_t(a)][incCount[size_t(a)]++] = t;
            auto [it, inserted] = edgeOf.emplace(edgeKey(a, b), int32_t(rawEdges.size()));
            if (inserted) rawEdges.push_back({std::min(a, b), std::max(a, b), t, -1});
            else rawEdges[size_t(it->second)].triB = t;
        }
    }

    grid.edges.resize(rawEdges.size());
    for (size_t e = 0; e < rawEdges.size(); ++e) {
        const HalfAdj& h = rawEdges[e];
        assert(h.triA >= 0 && h.triB >= 0);
        const geometry::Vec3 ca = grid.centre[size_t(h.left)], cb = grid.centre[size_t(h.right)];
        const geometry::Vec3 va = grid.triangles[size_t(h.triA)].circumcentre;
        const geometry::Vec3 vb = grid.triangles[size_t(h.triB)].circumcentre;
        const double dist = geometry::distanceBetween(ca, cb);
        const double len = geometry::distanceBetween(va, vb);
        const geometry::Vec3 mid = normalized(ca + cb);
        const geometry::Vec3 tangent = normalized((cb - ca) - mid * dot(cb - ca, mid));
        grid.edges[e] = {h.left, h.right, h.triA, h.triB, len, dist, len / dist, tangent};
    }

    // Order each cell's neighbours and incident Voronoi vertices strictly CCW around centre[i],
    // and compute the exact spherical Voronoi area from the circumcentre fan.
    grid.degree.resize(size_t(n));
    grid.neighbors.assign(size_t(n), {-1, -1, -1, -1, -1, -1});
    grid.cellEdges.assign(size_t(n), {-1, -1, -1, -1, -1, -1});
    grid.area.assign(size_t(n), 0.0);
    grid.radius.assign(size_t(n), 0.0);

    const double r2 = geometry::PlanetRadius * geometry::PlanetRadius;
    for (int32_t i = 0; i < n; ++i) {
        const uint8_t deg = incCount[size_t(i)];
        assert(deg == 5 || deg == 6);
        grid.degree[size_t(i)] = deg;
        int32_t curTri = incTris[size_t(i)][0];
        std::array<geometry::Vec3, 6> voronoiVerts{};
        for (uint8_t step = 0; step < deg; ++step) {
            const auto& f = faces[size_t(curTri)];
            const int pos = f[0] == i ? 0 : (f[1] == i ? 1 : 2);
            const int32_t nextV = f[size_t((pos + 1) % 3)];
            const int32_t prevV = f[size_t((pos + 2) % 3)];
            grid.neighbors[size_t(i)][step] = nextV;
            grid.cellEdges[size_t(i)][step] = edgeOf.at(edgeKey(i, nextV));
            voronoiVerts[step] = grid.triangles[size_t(curTri)].circumcentre;
            int32_t nextTri = -1;
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t cand = incTris[size_t(i)][k];
                if (cand == curTri) continue;
                const auto& cf = faces[size_t(cand)];
                const int cpos = cf[0] == i ? 0 : (cf[1] == i ? 1 : 2);
                if (cf[size_t((cpos + 1) % 3)] == prevV) { nextTri = cand; break; }
            }
            assert(nextTri >= 0);
            curTri = nextTri;
        }
        const geometry::Vec3 c = grid.centre[size_t(i)];
        double steradians = 0;
        for (uint8_t k = 0; k < deg; ++k)
            steradians += geometry::sphericalExcess(c, voronoiVerts[k], voronoiVerts[(k + 1) % deg]);
        grid.area[size_t(i)] = steradians * r2;
        grid.radius[size_t(i)] = std::sqrt(grid.area[size_t(i)] / std::numbers::pi);
    }
    buildSlopeWeights(grid);
    return grid;
}

} // namespace derivean::grid
