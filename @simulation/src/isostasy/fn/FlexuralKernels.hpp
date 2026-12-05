#pragma once

#include "isostasy/fn/FlexuralMultigrid.hpp"
#include "isostasy/fn/FlexuralSolver.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::isostasy::detail {

inline void ensureFlexGridCache(const grid::IcoGrid& grid, FlexWorkspace& ws) {
    const int n = grid.cells;
    if (ws.cachedCells == n && ws.baseWeights.size() == size_t(n)) return;
    ws.cachedCells = n;
    ws.nbrs.resize(size_t(n));
    ws.baseWeights.resize(size_t(n));
    ws.weights.resize(size_t(n));
    ws.invArea.resize(size_t(n));
    for (int i = 0; i < n; ++i) {
        ws.invArea[size_t(i)] = 1.0 / grid.area[size_t(i)];
        ws.nbrs[size_t(i)].fill(i);
        ws.baseWeights[size_t(i)].fill(0.0);
        for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
            ws.nbrs[size_t(i)][size_t(k)] = grid.neighbors[size_t(i)][size_t(k)];
            ws.baseWeights[size_t(i)][size_t(k)] = grid.edges[size_t(grid.cellEdges[size_t(i)][size_t(k)])].weight;
        }
    }
}

inline void flexEvalDiagBlock(const grid::IcoGrid& grid,
                              const std::array<double, 6>* __restrict wPtr,
                              const double* __restrict invA,
                              const double* __restrict rig,
                              const double* __restrict kPtr,
                              const double* __restrict rhsPtr,
                              const double* __restrict area,
                              const double* __restrict solPtr,
                              double* __restrict invDPtr,
                              std::array<double, 4>& outMoments, int first, int last) {
    double rhsInt = 0.0, solInt = 0.0, kInt = 0.0, rhsL2 = 0.0;
    for (int i = first; i < last; ++i) {
        const auto& w = wPtr[i];
        double sumW = 0.0, nbrDiag = 0.0;
        for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
            const double wk = w[k];
            if (wk == 0.0) continue;
            sumW += wk;
            const int j = grid.neighbors[size_t(i)][k];
            nbrDiag += rig[j] * (wk * invA[j]) * wk;
        }
        const double selfTerm = sumW * invA[i];
        const double diag = kPtr[i] + rig[i] * selfTerm * selfTerm + nbrDiag * invA[i];
        invDPtr[i] = 1.0 / std::max(kPtr[i], diag);
        const double a = area[i], r = rhsPtr[i];
        rhsInt += a * r; solInt += a * kPtr[i] * solPtr[i];
        kInt += a * kPtr[i]; rhsL2 += a * r * r;
    }
    outMoments = {rhsInt, solInt, kInt, rhsL2};
}

inline double flexReduceAscending(const double* partial, int blocks) {
    double sum = 0.0;
    for (int bi = 0; bi < blocks; ++bi) sum += partial[bi];
    return sum;
}

inline void flexPass1Range(const std::array<int32_t, 6>* __restrict nbrPtr,
                           const std::array<double, 6>* __restrict wPtr,
                           const double* __restrict invA,
                           const double* __restrict rig,
                           const double* __restrict in,
                           double* __restrict tmp, int begin, int end) {
    for (int i = begin; i < end; ++i) {
        const auto& nb = nbrPtr[i];
        const auto& w = wPtr[i];
        const double ci = in[i];
        const double s = w[0] * (in[nb[0]] - ci) + w[1] * (in[nb[1]] - ci) + w[2] * (in[nb[2]] - ci)
                       + w[3] * (in[nb[3]] - ci) + w[4] * (in[nb[4]] - ci) + w[5] * (in[nb[5]] - ci);
        tmp[i] = rig[i] * (s * invA[i]);
    }
}

inline double flexPass2DotRange(const std::array<int32_t, 6>* __restrict nbrPtr,
                                const std::array<double, 6>* __restrict wPtr,
                                const double* __restrict invA,
                                const double* __restrict k,
                                const double* __restrict in,
                                const double* __restrict tmp,
                                double* __restrict out,
                                const double* __restrict area, bool doDot, int begin, int end) {
    double acc = 0.0;
    for (int i = begin; i < end; ++i) {
        const auto& nb = nbrPtr[i];
        const auto& w = wPtr[i];
        const double si = tmp[i];
        const double s = w[0] * (tmp[nb[0]] - si) + w[1] * (tmp[nb[1]] - si) + w[2] * (tmp[nb[2]] - si)
                       + w[3] * (tmp[nb[3]] - si) + w[4] * (tmp[nb[4]] - si) + w[5] * (tmp[nb[5]] - si);
        const double ap = k[i] * in[i] + s * invA[i];
        out[i] = ap;
        if (doDot) acc += area[i] * in[i] * ap;
    }
    return acc;
}

inline double flexSmoothPass2Range(const FlexMgLevel& lv, const double* __restrict rhs, double* __restrict u,
                                   const double* __restrict tmp, const double* __restrict area,
                                   bool doDot, int begin, int end) {
    const auto* __restrict nbrPtr = lv.nbrs.data();
    const auto* __restrict wPtr = (lv.useBroken ? lv.weights : lv.baseWeights).data();
    const double* __restrict invA = lv.invArea.data();
    const double* __restrict k = lv.kNorm.data();
    const double* __restrict invD = lv.invDiag.data();
    double acc = 0.0;
    for (int i = begin; i < end; ++i) {
        const auto& nb = nbrPtr[i];
        const auto& w = wPtr[i];
        const double si = tmp[i];
        const double s = w[0] * (tmp[nb[0]] - si) + w[1] * (tmp[nb[1]] - si) + w[2] * (tmp[nb[2]] - si)
                       + w[3] * (tmp[nb[3]] - si) + w[4] * (tmp[nb[4]] - si) + w[5] * (tmp[nb[5]] - si);
        const double ap = k[i] * u[i] + s * invA[i];
        const double ui = u[i] + FlexSmootherOmega * invD[i] * (rhs[i] - ap);
        u[i] = ui;
        if (doDot) acc += area[i] * rhs[i] * ui;
    }
    return acc;
}

inline void flexResidualPass2Range(const FlexMgLevel& lv, const double* __restrict rhs, const double* __restrict u,
                                   const double* __restrict tmp, double* __restrict res, int begin, int end) {
    const auto* __restrict nbrPtr = lv.nbrs.data();
    const auto* __restrict wPtr = (lv.useBroken ? lv.weights : lv.baseWeights).data();
    const double* __restrict invA = lv.invArea.data();
    const double* __restrict k = lv.kNorm.data();
    for (int i = begin; i < end; ++i) {
        const auto& nb = nbrPtr[i];
        const auto& w = wPtr[i];
        const double si = tmp[i];
        const double s = w[0] * (tmp[nb[0]] - si) + w[1] * (tmp[nb[1]] - si) + w[2] * (tmp[nb[2]] - si)
                       + w[3] * (tmp[nb[3]] - si) + w[4] * (tmp[nb[4]] - si) + w[5] * (tmp[nb[5]] - si);
        res[i] = rhs[i] - (k[i] * u[i] + s * invA[i]);
    }
}

inline void flexRestrictRange(const FlexMgLevel& fine, FlexMgLevel& coarse, int begin, int end) {
    const double* __restrict fArea = fine.grid->area.data();
    const double* __restrict fRes = fine.res.data();
    const uint8_t* __restrict cDeg = coarse.grid->degree.data();
    const double* __restrict cInvA = coarse.invArea.data();
    const auto* __restrict childMids = fine.coarseChildMids.data();
    double* __restrict cRhs = coarse.rhs.data();
    for (int i = begin; i < end; ++i) {
        double acc = fArea[i] * fRes[i];
        const auto& mids = childMids[i];
        for (int k = 0; k < cDeg[i]; ++k) acc += 0.5 * fArea[mids[size_t(k)]] * fRes[mids[size_t(k)]];
        cRhs[i] = acc * cInvA[i];
    }
}

inline void flexProlongRange(const FlexMgLevel& fine, const FlexMgLevel& coarse,
                             double* __restrict uFine, int begin, int end) {
    const int nc = coarse.grid->cells;
    const double* __restrict cU = coarse.u.data();
    const auto* __restrict parents = fine.midParents.data();
    for (int i = begin; i < end; ++i) {
        if (i < nc) uFine[i] += cU[i];
        else {
            const auto [p0, p1] = parents[size_t(i - nc)];
            uFine[i] += 0.5 * (cU[p0] + cU[p1]);
        }
    }
}

} // namespace derivean::isostasy::detail
