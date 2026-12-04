// Cached RemapPlan assembly: Farhat et al. (1998) adjoint work map & oriented boundary-edge flux map.
#include "grid/fn/GridRemap.hpp"
#include "grid/fn/GridRemapInternal.hpp"

#include "grid/fn/IcoGrid.hpp"

#include <cassert>
#include <cmath>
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
        const geometry::Vec3 xa = coarse.centre[std::size_t(tri.v[0])];
        const geometry::Vec3 xb = coarse.centre[std::size_t(tri.v[1])];
        const geometry::Vec3 xc = coarse.centre[std::size_t(tri.v[2])];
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
            const int32_t c = map.coarseVerts[std::size_t(j)][std::size_t(k)];
            const int32_t pos = cursor[std::size_t(c)]++;
            map.fineIndices[std::size_t(pos)] = j;
            map.fineWeights[std::size_t(pos)] = map.weights[std::size_t(j)][std::size_t(k)];
        }
    }
    return map;
}

BoundaryEdgeMap buildBoundaryEdgeMap(const IcoGrid& coarse, const IcoGrid& fine, const RemapOverlapCsr& coarseToFine) {
    BoundaryEdgeMap map;
    map.coarseEdges = int32_t(coarse.edges.size());
    map.fineEdges = int32_t(fine.edges.size());
    std::vector<int32_t> owner(std::size_t(fine.cells), 0);
    for (int32_t j = 0; j < fine.cells; ++j) {
        int32_t best = 0;
        double bestArea = -1.0;
        for (int32_t k = coarseToFine.rowOffsets[std::size_t(j)]; k < coarseToFine.rowOffsets[std::size_t(j + 1)]; ++k) {
            if (coarseToFine.overlapAreaM2[std::size_t(k)] > bestArea) {
                bestArea = coarseToFine.overlapAreaM2[std::size_t(k)];
                best = coarseToFine.srcCols[std::size_t(k)];
            }
        }
        owner[std::size_t(j)] = best;
    }
    const auto findCoarseEdge = [&](int32_t a, int32_t b, double& sign) -> int32_t {
        for (uint8_t k = 0; k < coarse.degree[std::size_t(a)]; ++k) {
            if (coarse.neighbors[std::size_t(a)][k] == b) {
                const int32_t e = coarse.cellEdges[std::size_t(a)][k];
                sign = coarse.edges[std::size_t(e)].left == a ? 1.0 : -1.0;
                return e;
            }
        }
        return -1;
    };
    std::vector<std::vector<std::pair<int32_t, double>>> perCoarse(coarse.edges.size());
    for (int32_t fe = 0; fe < map.fineEdges; ++fe) {
        const auto& e = fine.edges[std::size_t(fe)];
        const int32_t oL = owner[std::size_t(e.left)], oR = owner[std::size_t(e.right)];
        if (oL == oR) continue;
        double sign = 1.0;
        const int32_t ce = findCoarseEdge(oL, oR, sign);
        if (ce >= 0) perCoarse[std::size_t(ce)].emplace_back(fe, sign);
    }
    map.coarseOffsets.assign(coarse.edges.size() + 1, 0);
    for (std::size_t ce = 0; ce < coarse.edges.size(); ++ce) {
        map.coarseOffsets[ce] = int32_t(map.fineEdgeIdx.size());
        for (const auto& [fe, s] : perCoarse[ce]) {
            map.fineEdgeIdx.push_back(fe);
            map.signedShare.push_back(s);
        }
    }
    map.coarseOffsets[coarse.edges.size()] = int32_t(map.fineEdgeIdx.size());
    map.fineOwner = std::move(owner);
    return map;
}

struct PlanKey {
    int srcLevel{};
    int dstLevel{};
    int32_t srcCells{};
    int32_t dstCells{};
    bool operator==(const PlanKey&) const = default;
};

struct PlanKeyHash {
    std::size_t operator()(const PlanKey& k) const noexcept {
        std::size_t h = std::hash<int>{}(k.srcLevel);
        h ^= std::hash<int>{}(k.dstLevel) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= std::hash<int32_t>{}(k.srcCells) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= std::hash<int32_t>{}(k.dstCells) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

} // namespace

std::shared_ptr<const RemapPlan> cachedRemapPlan(std::shared_ptr<const IcoGrid> src,
                                                 std::shared_ptr<const IcoGrid> dst) {
    assert(src && dst);
    const PlanKey key{src->level, dst->level, src->cells, dst->cells};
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
    const IcoGrid& coarse = plan->srcIsCoarser ? *plan->src : *plan->dst;
    const IcoGrid& fine = plan->srcIsCoarser ? *plan->dst : *plan->src;
    const RemapOverlapCsr& c2f = plan->srcIsCoarser ? plan->srcToDst : plan->dstToSrc;
    plan->coarseToFineWork = buildWorkMap(coarse, fine);
    plan->fineToCoarseEdges = buildBoundaryEdgeMap(coarse, fine, c2f);
    std::lock_guard<std::mutex> lock(cacheMutex);
    auto [it, inserted] = cache.emplace(key, std::move(plan));
    return it->second;
}

} // namespace derivean::grid
