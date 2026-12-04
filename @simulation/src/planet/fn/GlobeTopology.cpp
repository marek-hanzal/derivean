#include "planet/fn/GlobeMeshInternal.hpp"

#include <algorithm>
#include <cassert>
#include <mutex>
#include <unordered_map>

namespace derivean::planet {
namespace {

uint64_t edgePairKey(uint32_t a, uint32_t b) {
    const uint32_t lo = std::min(a, b), hi = std::max(a, b);
    return (uint64_t(lo) << 32) | uint64_t(hi);
}

int32_t findEdgeBetween(const grid::IcoGrid& grid, int32_t a, int32_t b) {
    const uint8_t deg = grid.degree[size_t(a)];
    for (uint8_t k = 0; k < deg; ++k) {
        if (grid.neighbors[size_t(a)][k] == b) return grid.cellEdges[size_t(a)][k];
    }
    return -1;
}

std::shared_ptr<const GlobeTopology> buildGlobeTopology(const grid::IcoGrid& grid, int subdivideSteps) {
    auto topo = std::make_shared<GlobeTopology>();
    topo->coarseCells = grid.cells;
    topo->coarseTris = grid.triangles.size();
    topo->coarseEdges = grid.edges.size();
    if (!grid.centre.empty()) {
        topo->firstCentre = grid.centre.front();
        topo->lastCentre = grid.centre.back();
    }

    topo->verts = grid.centre;
    topo->samples.resize(size_t(grid.cells));
    topo->coarseFace.assign(size_t(grid.cells), -1);
    std::vector<double> coeffSum(size_t(grid.cells), 1.0);
    std::vector<int32_t> triCoarseFace;
    std::vector<uint8_t> hasSample(size_t(grid.cells), 0);
    for (size_t f = 0; f < grid.triangles.size(); ++f) {
        const grid::IcoTriangle& t = grid.triangles[f];
        for (int k = 0; k < 3; ++k) {
            const size_t vi = size_t(t.v[k]);
            if (!hasSample[vi]) {
                hasSample[vi] = 1;
                topo->samples[vi] = {{t.v[0], t.v[1], t.v[2]},
                                     {k == 0 ? 1.0 : 0.0, k == 1 ? 1.0 : 0.0, k == 2 ? 1.0 : 0.0}};
                topo->coarseFace[vi] = int32_t(f);
            }
        }
    }

    if (subdivideSteps <= 0) {
        topo->tris.reserve(grid.triangles.size());
        for (const grid::IcoTriangle& t : grid.triangles)
            topo->tris.push_back({uint32_t(t.v[0]), uint32_t(t.v[1]), uint32_t(t.v[2])});
    } else if (grid.cellEdges.size() == size_t(grid.cells)
               && grid.degree.size() == size_t(grid.cells)
               && grid.neighbors.size() == size_t(grid.cells)
               && !grid.edges.empty()) {
        const size_t baseVerts = size_t(grid.cells);
        const size_t edgeCount = grid.edges.size();
        topo->verts.resize(baseVerts + edgeCount);
        topo->samples.resize(baseVerts + edgeCount);
        topo->coarseFace.resize(baseVerts + edgeCount, -1);
        coeffSum.resize(baseVerts + edgeCount, 1.0);
        for (size_t ei = 0; ei < edgeCount; ++ei) {
            const grid::IcoEdge& e = grid.edges[ei];
            const size_t mv = baseVerts + ei;
            const geometry::Vec3 chord = grid.centre[size_t(e.left)] + grid.centre[size_t(e.right)];
            const double norm = length(chord);
            topo->verts[mv] = chord * (1.0 / norm);
            coeffSum[mv] = 2.0 / norm;
            const int32_t f = e.triA;
            assert(f >= 0 && size_t(f) < grid.triangles.size());
            topo->coarseFace[mv] = f;
            const grid::IcoTriangle& t = grid.triangles[size_t(f)];
            grid::TriangleSample s{{t.v[0], t.v[1], t.v[2]}, {0.0, 0.0, 0.0}};
            for (int k = 0; k < 3; ++k) {
                if (t.v[k] == e.left || t.v[k] == e.right) s.w[k] = 0.5;
            }
            topo->samples[mv] = s;
        }
        topo->tris.reserve(grid.triangles.size() * 4);
        if (subdivideSteps >= 2) triCoarseFace.reserve(grid.triangles.size() * 4);
        for (size_t f = 0; f < grid.triangles.size(); ++f) {
            const grid::IcoTriangle& t = grid.triangles[f];
            const uint32_t v0 = uint32_t(t.v[0]), v1 = uint32_t(t.v[1]), v2 = uint32_t(t.v[2]);
            const int32_t e01 = findEdgeBetween(grid, t.v[0], t.v[1]);
            const int32_t e12 = findEdgeBetween(grid, t.v[1], t.v[2]);
            const int32_t e20 = findEdgeBetween(grid, t.v[2], t.v[0]);
            assert(e01 >= 0 && e12 >= 0 && e20 >= 0);
            const uint32_t m01 = uint32_t(baseVerts) + uint32_t(e01);
            const uint32_t m12 = uint32_t(baseVerts) + uint32_t(e12);
            const uint32_t m20 = uint32_t(baseVerts) + uint32_t(e20);
            topo->tris.push_back({v0, m01, m20});
            topo->tris.push_back({v1, m12, m01});
            topo->tris.push_back({v2, m20, m12});
            topo->tris.push_back({m01, m12, m20});
            if (subdivideSteps >= 2) {
                for (int c = 0; c < 4; ++c) triCoarseFace.push_back(int32_t(f));
            }
        }
    } else {
        std::unordered_map<uint64_t, uint32_t> mid;
        mid.reserve(grid.triangles.size() * 2);
        topo->verts.reserve(topo->verts.size() + grid.triangles.size() * 3 / 2);
        topo->samples.reserve(topo->samples.size() + grid.triangles.size() * 3 / 2);
        topo->coarseFace.reserve(topo->coarseFace.size() + grid.triangles.size() * 3 / 2);
        coeffSum.reserve(coeffSum.size() + grid.triangles.size() * 3 / 2);
        topo->tris.reserve(grid.triangles.size() * 4);
        if (subdivideSteps >= 2) triCoarseFace.reserve(grid.triangles.size() * 4);
        const auto split = [&](const grid::IcoTriangle& t, int32_t f, int ia, int ib) -> uint32_t {
            const uint32_t a = uint32_t(t.v[ia]), b = uint32_t(t.v[ib]);
            const auto [it, inserted] = mid.emplace(edgePairKey(a, b), uint32_t(topo->verts.size()));
            if (inserted) {
                const geometry::Vec3 chord = topo->verts[a] + topo->verts[b];
                const double norm = length(chord);
                topo->verts.push_back(chord * (1.0 / norm));
                coeffSum.push_back(2.0 / norm);
                grid::TriangleSample s{{t.v[0], t.v[1], t.v[2]}, {0.0, 0.0, 0.0}};
                s.w[ia] = 0.5;
                s.w[ib] = 0.5;
                topo->samples.push_back(s);
                topo->coarseFace.push_back(f);
            }
            return it->second;
        };
        for (size_t f = 0; f < grid.triangles.size(); ++f) {
            const grid::IcoTriangle& t = grid.triangles[f];
            const uint32_t v0 = uint32_t(t.v[0]), v1 = uint32_t(t.v[1]), v2 = uint32_t(t.v[2]);
            const uint32_t m01 = split(t, int32_t(f), 0, 1);
            const uint32_t m12 = split(t, int32_t(f), 1, 2);
            const uint32_t m20 = split(t, int32_t(f), 2, 0);
            topo->tris.push_back({v0, m01, m20});
            topo->tris.push_back({v1, m12, m01});
            topo->tris.push_back({v2, m20, m12});
            topo->tris.push_back({m01, m12, m20});
            if (subdivideSteps >= 2) {
                for (int c = 0; c < 4; ++c) triCoarseFace.push_back(int32_t(f));
            }
        }
    }

    if (subdivideSteps >= 2) {
        // Second midpoint subdivision preserves exact spherical homogeneous barycentrics on
        // each coarse face so vertices align 1:1 with DetailGrid (55.8 km at L5).
        const size_t parentTris = topo->tris.size();
        const size_t estEdges = parentTris * 3 / 2;
        std::unordered_map<uint64_t, uint32_t> mid;
        mid.reserve(estEdges + estEdges / 4);
        topo->verts.reserve(topo->verts.size() + estEdges);
        topo->samples.reserve(topo->samples.size() + estEdges);
        topo->coarseFace.reserve(topo->coarseFace.size() + estEdges);
        coeffSum.reserve(coeffSum.size() + estEdges);
        std::vector<std::array<uint32_t, 3>> nextTris;
        nextTris.reserve(parentTris * 4);
        const auto addHomog = [&](uint32_t v, const std::array<int32_t, 3>& orig, std::array<double, 3>& c) {
            const grid::TriangleSample& s = topo->samples[v];
            const double cs = coeffSum[v];
            for (int k = 0; k < 3; ++k) {
                if (s.w[k] == 0.0) continue;
                for (int j = 0; j < 3; ++j) {
                    if (orig[j] == s.v[k]) { c[j] += s.w[k] * cs; break; }
                }
            }
        };
        const auto split2 = [&](uint32_t a, uint32_t b, int32_t cf) -> uint32_t {
            const auto [it, inserted] = mid.emplace(edgePairKey(a, b), uint32_t(topo->verts.size()));
            if (inserted) {
                const geometry::Vec3 chord = topo->verts[a] + topo->verts[b];
                const double norm = length(chord);
                topo->verts.push_back(chord * (1.0 / norm));
                const auto& orig = grid.triangles[size_t(cf)].v;
                std::array<double, 3> c{0.0, 0.0, 0.0};
                addHomog(a, orig, c);
                addHomog(b, orig, c);
                const double sum = c[0] + c[1] + c[2];
                coeffSum.push_back(sum / norm);
                const double w1 = c[1] / sum;
                const double w2 = c[0] == 0.0 ? (1.0 - w1) : (c[2] / sum);
                const double w0 = std::max(0.0, 1.0 - (w1 + w2));
                topo->samples.push_back({orig, {w0, w1, w2}});
                topo->coarseFace.push_back(cf);
            }
            return it->second;
        };
        for (size_t f = 0; f < parentTris; ++f) {
            const auto [v0, v1, v2] = topo->tris[f];
            const int32_t cf = triCoarseFace[f];
            const uint32_t m01 = split2(v0, v1, cf);
            const uint32_t m12 = split2(v1, v2, cf);
            const uint32_t m20 = split2(v2, v0, cf);
            nextTris.push_back({v0, m01, m20});
            nextTris.push_back({v1, m12, m01});
            nextTris.push_back({v2, m20, m12});
            nextTris.push_back({m01, m12, m20});
        }
        topo->tris.swap(nextTris);
    }

    buildGlobeAdjacency(*topo);
    return topo;
}

} // namespace

std::shared_ptr<const GlobeTopology> cachedGlobeTopology(const grid::IcoGrid& grid, int subdivideSteps) {
    assert(subdivideSteps >= 0 && subdivideSteps <= 2);
    if (grid.level >= 0 && grid.level <= 7 && !grid.centre.empty()) {
        const size_t scale = size_t(1) << (2 * grid.level);
        const bool isStandardIco = grid.cells == int32_t(10 * scale + 2)
            && grid.triangles.size() == 20 * scale
            && grid.edges.size() == 30 * scale;
        if (!isStandardIco) return buildGlobeTopology(grid, subdivideSteps);
        static std::mutex cacheMutex;
        static std::array<std::shared_ptr<const GlobeTopology>, 24> cache;
        const size_t slot = size_t(grid.level * 3 + subdivideSteps);
        std::lock_guard<std::mutex> lock(cacheMutex);
        auto& entry = cache[slot];
        if (entry && entry->coarseCells == grid.cells && entry->coarseTris == grid.triangles.size()
            && entry->coarseEdges == grid.edges.size()
            && entry->firstCentre.x == grid.centre.front().x
            && entry->firstCentre.y == grid.centre.front().y
            && entry->firstCentre.z == grid.centre.front().z
            && entry->lastCentre.x == grid.centre.back().x
            && entry->lastCentre.y == grid.centre.back().y
            && entry->lastCentre.z == grid.centre.back().z) {
            return entry;
        }
        auto built = buildGlobeTopology(grid, subdivideSteps);
        entry = built;
        return built;
    }
    return buildGlobeTopology(grid, subdivideSteps);
}

} // namespace derivean::planet
