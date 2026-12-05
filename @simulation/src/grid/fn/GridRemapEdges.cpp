// Area-overlap-consistent oriented boundary-edge flux restriction on S^2.
// Ensures exact commuting finite-volume divergence B_C * R_edge == R_area * B_F across every
// fine edge, including intra-owner fine edges with asymmetric neighbor area overlaps.
#include "grid/fn/GridRemapInternal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::grid::detail {

BoundaryEdgeMap buildBoundaryEdgeMap(const IcoGrid& coarse, const IcoGrid& fine,
                                     const RemapOverlapCsr& coarseToFine) {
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
    std::vector<int32_t> stamp, parent, queue;
    int32_t curStamp = 0;

    const auto addShare = [&](int32_t ce, int32_t fe, double val) {
        auto& dst = perCoarse[std::size_t(ce)];
        if (!dst.empty() && dst.back().first == fe) dst.back().second += val;
        else dst.emplace_back(fe, val);
    };

    const auto routePair = [&](int32_t fe, int32_t src, int32_t dst, double weight) {
        double sign = 1.0;
        if (const int32_t ce = findCoarseEdge(src, dst, sign); ce >= 0) {
            addShare(ce, fe, weight * sign);
            return;
        }
        std::array<int32_t, 6> mids{};
        int midCount = 0;
        for (uint8_t k = 0; k < coarse.degree[std::size_t(src)]; ++k) {
            const int32_t m = coarse.neighbors[std::size_t(src)][k];
            double s2 = 1.0;
            if (findCoarseEdge(m, dst, s2) >= 0) mids[std::size_t(midCount++)] = m;
        }
        if (midCount > 0) {
            const double w = weight / double(midCount);
            for (int i = 0; i < midCount; ++i) {
                double s1 = 1.0, s2 = 1.0;
                const int32_t e1 = findCoarseEdge(src, mids[std::size_t(i)], s1);
                const int32_t e2 = findCoarseEdge(mids[std::size_t(i)], dst, s2);
                addShare(e1, fe, w * s1);
                addShare(e2, fe, w * s2);
            }
            return;
        }
        if (stamp.empty()) {
            stamp.assign(std::size_t(coarse.cells), 0);
            parent.assign(std::size_t(coarse.cells), -1);
        }
        ++curStamp;
        queue.assign(1, src);
        stamp[std::size_t(src)] = curStamp;
        parent[std::size_t(src)] = -1;
        for (std::size_t head = 0; head < queue.size() && stamp[std::size_t(dst)] != curStamp; ++head) {
            const int32_t u = queue[head];
            for (uint8_t k = 0; k < coarse.degree[std::size_t(u)]; ++k) {
                const int32_t v = coarse.neighbors[std::size_t(u)][k];
                if (stamp[std::size_t(v)] == curStamp) continue;
                stamp[std::size_t(v)] = curStamp;
                parent[std::size_t(v)] = u;
                queue.push_back(v);
                if (v == dst) break;
            }
        }
        if (stamp[std::size_t(dst)] != curStamp) return;
        for (int32_t v = dst; v != src; v = parent[std::size_t(v)]) {
            double s = 1.0;
            if (const int32_t ce = findCoarseEdge(parent[std::size_t(v)], v, s); ce >= 0)
                addShare(ce, fe, weight * s);
        }
    };

    // For fine edge fe = (a -> b), the area-remapped divergence is d_c = w(c, a) - w(c, b) with sum_c d_c == 0.
    // Routing weight s_p * (-s_n) / negSum for each (source p, sink n) satisfies B_C * R_edge == R_area * B_F identically.
    std::vector<std::pair<int32_t, double>> delta;
    delta.reserve(16);
    for (int32_t fe = 0; fe < map.fineEdges; ++fe) {
        const auto& e = fine.edges[std::size_t(fe)];
        const int32_t a = e.left, b = e.right;
        const double invA = coarseToFine.dstAreaM2[std::size_t(a)] > 0.0
            ? (1.0 / coarseToFine.dstAreaM2[std::size_t(a)]) : 0.0;
        const double invB = coarseToFine.dstAreaM2[std::size_t(b)] > 0.0
            ? (1.0 / coarseToFine.dstAreaM2[std::size_t(b)]) : 0.0;
        delta.clear();
        for (int32_t k = coarseToFine.rowOffsets[std::size_t(a)]; k < coarseToFine.rowOffsets[std::size_t(a + 1)]; ++k)
            delta.emplace_back(coarseToFine.srcCols[std::size_t(k)], coarseToFine.overlapAreaM2[std::size_t(k)] * invA);
        for (int32_t k = coarseToFine.rowOffsets[std::size_t(b)]; k < coarseToFine.rowOffsets[std::size_t(b + 1)]; ++k) {
            const int32_t c = coarseToFine.srcCols[std::size_t(k)];
            const double w = coarseToFine.overlapAreaM2[std::size_t(k)] * invB;
            bool merged = false;
            for (auto& [dc, dw] : delta) {
                if (dc == c) { dw -= w; merged = true; break; }
            }
            if (!merged) delta.emplace_back(c, -w);
        }
        double posSum = 0.0, negSum = 0.0;
        for (const auto& [c, dw] : delta) {
            if (dw > 0.0) posSum += dw;
            else if (dw < 0.0) negSum -= dw;
        }
        if (!(posSum > 1.0e-15) || !(negSum > 1.0e-15)) continue;
        std::sort(delta.begin(), delta.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        const double invNeg = 1.0 / negSum;
        for (const auto& [p, sp] : delta) {
            if (!(sp > 0.0)) continue;
            for (const auto& [n, sn] : delta) {
                if (!(sn < 0.0)) continue;
                routePair(fe, p, n, sp * (-sn) * invNeg);
            }
        }
    }

    map.coarseOffsets.assign(coarse.edges.size() + 1, 0);
    for (std::size_t ce = 0; ce < coarse.edges.size(); ++ce) {
        map.coarseOffsets[ce] = int32_t(map.fineEdgeIdx.size());
        for (const auto& [fe, s] : perCoarse[ce]) {
            if (std::abs(s) <= 1.0e-15) continue;
            map.fineEdgeIdx.push_back(fe);
            map.signedShare.push_back(s);
        }
    }
    map.coarseOffsets[coarse.edges.size()] = int32_t(map.fineEdgeIdx.size());
    map.fineOwner = std::move(owner);
    return map;
}

} // namespace derivean::grid::detail
