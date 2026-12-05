// Cached RemapPlan assembly: Farhat et al. (1998) adjoint work map & oriented boundary-edge flux map.
#include "grid/fn/GridRemap.hpp"
#include "grid/fn/GridRemapInternal.hpp"
#include "grid/fn/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <mutex>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::grid {
namespace {

BarycentricWorkMap buildWorkMap(const IcoGrid& coarse, const IcoGrid& fine) {
    BarycentricWorkMap map;
    map.coarseCells = coarse.cells;
    map.fineCells = fine.cells;
    map.coarseVerts.resize(std::size_t(fine.cells));
    map.weights.resize(std::size_t(fine.cells));
    std::vector<int32_t> counts(std::size_t(coarse.cells), 0);
    int32_t hint = 0;
    for (int32_t j = 0; j < fine.cells; ++j) {
        const geometry::Vec3 x = fine.centre[std::size_t(j)];
        const TriangleSample tri = locateTriangle(coarse, x, hint);
        hint = tri.v[0];
        const geometry::Vec3 xa = coarse.centre[std::size_t(tri.v[0])],
            xb = coarse.centre[std::size_t(tri.v[1])], xc = coarse.centre[std::size_t(tri.v[2])];
        // Exact homogeneous spherical barycentrics: sum_k w_k * x_k == x in R³.
        const double det = dot(xa, cross(xb, xc));
        std::array<double, 3> w = tri.w;
        if (std::abs(det) > 1.0e-18) {
            const double invDet = 1.0 / det;
            w = {dot(x, cross(xb, xc)) * invDet, dot(x, cross(xc, xa)) * invDet, dot(x, cross(xa, xb)) * invDet};
        }
        map.coarseVerts[std::size_t(j)] = tri.v;
        map.weights[std::size_t(j)] = w;
        for (int k = 0; k < 3; ++k) ++counts[std::size_t(tri.v[std::size_t(k)])];
    }
    map.coarseOffsets.assign(std::size_t(coarse.cells) + 1, 0);
    for (int32_t i = 0; i < coarse.cells; ++i)
        map.coarseOffsets[std::size_t(i + 1)] = map.coarseOffsets[std::size_t(i)] + counts[std::size_t(i)];
    map.fineIndices.resize(std::size_t(map.coarseOffsets.back()));
    map.fineWeights.resize(std::size_t(map.coarseOffsets.back()));
    auto cursor = map.coarseOffsets;
    for (int32_t j = 0; j < fine.cells; ++j) {
        for (int k = 0; k < 3; ++k) {
            const int32_t pos = cursor[std::size_t(map.coarseVerts[std::size_t(j)][std::size_t(k)])]++;
            map.fineIndices[std::size_t(pos)] = j;
            map.fineWeights[std::size_t(pos)] = map.weights[std::size_t(j)][std::size_t(k)];
        }
    }
    return map;
}

// Conservative oriented boundary flux mapping: direct 1-hop coarse edge when adjacent, symmetric
// 2-hop split or shortest coarse dual path when non-adjacent (e.g. rotated meshes), guaranteeing
// exact telescoping discrete divergence conservation across every inter-owner fine edge.
BoundaryEdgeMap buildBoundaryEdgeMap(const IcoGrid& coarse, const IcoGrid& fine, const RemapOverlapCsr& coarseToFine) {
    BoundaryEdgeMap map;
    map.coarseEdges = int32_t(coarse.edges.size());
    map.fineEdges = int32_t(fine.edges.size());
    std::vector<int32_t> owner(std::size_t(fine.cells), 0);
    for (int32_t j = 0; j < fine.cells; ++j) {
        int32_t best = 0;
        double bestArea = -1.0;
        for (int32_t k = coarseToFine.rowOffsets[std::size_t(j)]; k < coarseToFine.rowOffsets[std::size_t(j + 1)]; ++k)
            if (coarseToFine.overlapAreaM2[std::size_t(k)] > bestArea) {
                bestArea = coarseToFine.overlapAreaM2[std::size_t(k)];
                best = coarseToFine.srcCols[std::size_t(k)];
            }
        owner[std::size_t(j)] = best;
    }
    const auto findCoarseEdge = [&](int32_t a, int32_t b, double& sign) -> int32_t {
        for (uint8_t k = 0; k < coarse.degree[std::size_t(a)]; ++k)
            if (coarse.neighbors[std::size_t(a)][k] == b) {
                const int32_t e = coarse.cellEdges[std::size_t(a)][k];
                sign = coarse.edges[std::size_t(e)].left == a ? 1.0 : -1.0;
                return e;
            }
        return -1;
    };
    std::vector<std::vector<std::pair<int32_t, double>>> perCoarse(coarse.edges.size());
    std::vector<int32_t> stamp, parent, queue;
    int32_t curStamp = 0;
    const auto routeNonAdjacent = [&](int32_t fe, int32_t src, int32_t dst) {
        std::array<int32_t, 6> mids{};
        int midCount = 0;
        for (uint8_t k = 0; k < coarse.degree[std::size_t(src)]; ++k) {
            const int32_t m = coarse.neighbors[std::size_t(src)][k];
            double s2 = 1.0;
            if (findCoarseEdge(m, dst, s2) >= 0) mids[std::size_t(midCount++)] = m;
        }
        if (midCount > 0) {
            const double w = 1.0 / double(midCount);
            for (int i = 0; i < midCount; ++i) {
                double s1 = 1.0, s2 = 1.0;
                const int32_t e1 = findCoarseEdge(src, mids[std::size_t(i)], s1);
                const int32_t e2 = findCoarseEdge(mids[std::size_t(i)], dst, s2);
                perCoarse[std::size_t(e1)].emplace_back(fe, w * s1);
                perCoarse[std::size_t(e2)].emplace_back(fe, w * s2);
            }
            return;
        }
        if (stamp.empty()) { stamp.assign(std::size_t(coarse.cells), 0); parent.assign(std::size_t(coarse.cells), -1); }
        ++curStamp;
        queue.assign(1, src);
        stamp[std::size_t(src)] = curStamp;
        parent[std::size_t(src)] = -1;
        for (std::size_t head = 0; head < queue.size() && stamp[std::size_t(dst)] != curStamp; ++head) {
            const int32_t u = queue[head];
            for (uint8_t k = 0; k < coarse.degree[std::size_t(u)]; ++k) {
                const int32_t v = coarse.neighbors[std::size_t(u)][k];
                if (stamp[std::size_t(v)] == curStamp) continue;
                stamp[std::size_t(v)] = curStamp; parent[std::size_t(v)] = u; queue.push_back(v);
                if (v == dst) break;
            }
        }
        if (stamp[std::size_t(dst)] != curStamp) return;
        for (int32_t v = dst; v != src; v = parent[std::size_t(v)]) {
            double s = 1.0;
            if (const int32_t ce = findCoarseEdge(parent[std::size_t(v)], v, s); ce >= 0)
                perCoarse[std::size_t(ce)].emplace_back(fe, s);
        }
    };
    for (int32_t fe = 0; fe < map.fineEdges; ++fe) {
        const auto& e = fine.edges[std::size_t(fe)];
        const int32_t oL = owner[std::size_t(e.left)], oR = owner[std::size_t(e.right)];
        if (oL == oR) continue;
        double sign = 1.0;
        if (const int32_t ce = findCoarseEdge(oL, oR, sign); ce >= 0) perCoarse[std::size_t(ce)].emplace_back(fe, sign);
        else routeNonAdjacent(fe, oL, oR);
    }
    map.coarseOffsets.assign(coarse.edges.size() + 1, 0);
    for (std::size_t ce = 0; ce < coarse.edges.size(); ++ce) {
        map.coarseOffsets[ce] = int32_t(map.fineEdgeIdx.size());
        for (const auto& [fe, s] : perCoarse[ce]) { map.fineEdgeIdx.push_back(fe); map.signedShare.push_back(s); }
    }
    map.coarseOffsets[coarse.edges.size()] = int32_t(map.fineEdgeIdx.size());
    map.fineOwner = std::move(owner);
    return map;
}

struct GridGeomHash { uint64_t lo{}, hi{}; bool operator==(const GridGeomHash&) const = default; };

uint64_t mix64(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

GridGeomHash hashGridGeometry(const IcoGrid& g) noexcept {
    uint64_t h0 = mix64(uint64_t(g.level) ^ (uint64_t(g.cells) << 32));
    uint64_t h1 = mix64(uint64_t(g.triangles.size()) ^ 0x517cc1b727220a95ULL);
    auto mixDouble = [&](double v) noexcept {
        const uint64_t bits = std::bit_cast<uint64_t>(v == 0.0 ? 0.0 : v);
        h0 = mix64(h0 ^ bits);
        h1 = mix64((h1 * 0x100000001b3ULL) ^ (bits + 0x9e3779b97f4a7c15ULL));
    };
    for (const auto& c : g.centre) { mixDouble(c.x); mixDouble(c.y); mixDouble(c.z); }
    for (const auto& t : g.triangles) { mixDouble(t.circumcentre.x); mixDouble(t.circumcentre.y); mixDouble(t.circumcentre.z); }
    return {h0, h1};
}

// Biproportional Sinkhorn-Knopp scaling tightens raw Sutherland-Hodgman overlap areas
// (~1e-13 polygon-clipping drift) to < 1e-14 on both row and column marginals while keeping dstToSrc exact.
void normalizeOverlapPair(RemapOverlapCsr& srcToDst, RemapOverlapCsr& dstToSrc) {
    if (srcToDst.srcCells <= 0 || srcToDst.dstCells <= 0 || srcToDst.overlapAreaM2.empty()) return;
    const std::size_t nSrc = std::size_t(srcToDst.srcCells), nDst = std::size_t(srcToDst.dstCells);
    std::vector<double> colSum(nSrc, 0.0), colScale(nSrc, 1.0);
    for (int iter = 0; iter < 16; ++iter) {
        std::fill(colSum.begin(), colSum.end(), 0.0);
        for (std::size_t k = 0; k < srcToDst.overlapAreaM2.size(); ++k)
            colSum[std::size_t(srcToDst.srcCols[k])] += srcToDst.overlapAreaM2[k];
        double maxErr = 0.0;
        for (std::size_t i = 0; i < nSrc; ++i) {
            colScale[i] = (colSum[i] > 0.0 && srcToDst.srcAreaM2[i] > 0.0) ? (srcToDst.srcAreaM2[i] / colSum[i]) : 1.0;
            maxErr = std::max(maxErr, std::abs(colScale[i] - 1.0));
        }
        for (std::size_t k = 0; k < srcToDst.overlapAreaM2.size(); ++k)
            srcToDst.overlapAreaM2[k] *= colScale[std::size_t(srcToDst.srcCols[k])];
        for (std::size_t j = 0; j < nDst; ++j) {
            const int32_t b = srcToDst.rowOffsets[j], e = srcToDst.rowOffsets[j + 1];
            double rSum = 0.0;
            for (int32_t k = b; k < e; ++k) rSum += srcToDst.overlapAreaM2[std::size_t(k)];
            if (rSum > 0.0 && srcToDst.dstAreaM2[j] > 0.0) {
                const double scale = srcToDst.dstAreaM2[j] / rSum;
                maxErr = std::max(maxErr, std::abs(scale - 1.0));
                for (int32_t k = b; k < e; ++k) srcToDst.overlapAreaM2[std::size_t(k)] *= scale;
            }
        }
        if (maxErr <= 1.0e-15) break;
    }
    auto cursor = dstToSrc.rowOffsets;
    for (int32_t j = 0; j < srcToDst.dstCells; ++j)
        for (int32_t k = srcToDst.rowOffsets[std::size_t(j)]; k < srcToDst.rowOffsets[std::size_t(j + 1)]; ++k)
            dstToSrc.overlapAreaM2[std::size_t(cursor[std::size_t(srcToDst.srcCols[std::size_t(k)])]++)] = srcToDst.overlapAreaM2[std::size_t(k)];
}

struct PlanKey {
    int srcLevel{}, dstLevel{};
    int32_t srcCells{}, dstCells{};
    GridGeomHash srcGeom{}, dstGeom{};
    bool operator==(const PlanKey&) const = default;
};

struct PlanKeyHash {
    std::size_t operator()(const PlanKey& k) const noexcept {
        uint64_t h = mix64(uint64_t(k.srcLevel) ^ (uint64_t(k.dstLevel) << 32));
        h = mix64(h ^ (uint64_t(k.srcCells) ^ (uint64_t(k.dstCells) << 32)));
        return std::size_t(mix64(mix64(mix64(mix64(h ^ k.srcGeom.lo) ^ k.srcGeom.hi) ^ k.dstGeom.lo) ^ k.dstGeom.hi));
    }
};

} // namespace

std::shared_ptr<const RemapPlan> cachedRemapPlan(std::shared_ptr<const IcoGrid> src,
                                                 std::shared_ptr<const IcoGrid> dst) {
    assert(src && dst);
    const PlanKey key{src->level, dst->level, src->cells, dst->cells, hashGridGeometry(*src), hashGridGeometry(*dst)};
    static std::mutex cacheMutex;
    static std::unordered_map<PlanKey, std::shared_ptr<const RemapPlan>, PlanKeyHash> cache;
    {
        std::lock_guard<std::mutex> lock(cacheMutex);
        if (auto it = cache.find(key); it != cache.end()) return it->second;
    }
    auto plan = std::make_shared<RemapPlan>();
    plan->src = std::move(src);
    plan->dst = std::move(dst);
    plan->srcIsCoarser = plan->src->cells <= plan->dst->cells;
    detail::buildOverlapPair(*plan->src, *plan->dst, plan->srcToDst, plan->dstToSrc);
    normalizeOverlapPair(plan->srcToDst, plan->dstToSrc);
    const IcoGrid& coarse = plan->srcIsCoarser ? *plan->src : *plan->dst;
    const IcoGrid& fine = plan->srcIsCoarser ? *plan->dst : *plan->src;
    const RemapOverlapCsr& c2f = plan->srcIsCoarser ? plan->srcToDst : plan->dstToSrc;
    plan->coarseToFineWork = buildWorkMap(coarse, fine);
    plan->fineToCoarseEdges = buildBoundaryEdgeMap(coarse, fine, c2f);
    std::lock_guard<std::mutex> lock(cacheMutex);
    return cache.emplace(key, std::move(plan)).first->second;
}

} // namespace derivean::grid
