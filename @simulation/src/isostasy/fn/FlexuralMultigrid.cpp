#include "isostasy/fn/FlexuralMultigrid.hpp"

#include "core/service/Workers.hpp"
#include "isostasy/fn/FlexuralKernels.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::isostasy {
namespace {

void applyLevelPass1(const FlexMgLevel& lv, const double* in, double* tmp, int b, int e) {
    detail::flexPass1Range(lv.nbrs.data(), (lv.useBroken ? lv.weights : lv.baseWeights).data(),
                           lv.invArea.data(), lv.rigidity.data(), in, tmp, b, e);
}

void solveCoarseExactCg(FlexMgLevel& lv, const double* __restrict rhs, double* __restrict u) {
    const int n = lv.grid->cells;
    const double* __restrict area = lv.grid->area.data();
    const auto* __restrict wPtr = (lv.useBroken ? lv.weights : lv.baseWeights).data();
    std::fill_n(u, n, 0.0);
    double err = 0.0, rhsScale = 0.0;
    for (int i = 0; i < n; ++i) {
        const size_t ui = size_t(i);
        lv.res[ui] = rhs[ui];
        lv.z[ui] = rhs[ui] * lv.invDiag[ui];
        lv.p[ui] = lv.z[ui];
        err += area[ui] * lv.res[ui] * lv.z[ui];
        rhsScale += area[ui] * rhs[ui] * rhs[ui] * lv.invDiag[ui];
    }
    const double target = rhsScale * 1.0e-20;
    for (int it = 0; it < 128 && err > target && std::isfinite(err); ++it) {
        applyLevelPass1(lv, lv.p.data(), lv.tmp.data(), 0, n);
        const double denom = detail::flexPass2DotRange(
            lv.nbrs.data(), wPtr, lv.invArea.data(), lv.kNorm.data(),
            lv.p.data(), lv.tmp.data(), lv.ap.data(), area, true, 0, n);
        if (!(denom > 0.0)) break;
        const double alpha = err / denom;
        double next = 0.0;
        for (int i = 0; i < n; ++i) {
            const size_t ui = size_t(i);
            u[ui] += alpha * lv.p[ui];
            lv.res[ui] -= alpha * lv.ap[ui];
            lv.z[ui] = lv.res[ui] * lv.invDiag[ui];
            next += area[ui] * lv.res[ui] * lv.z[ui];
        }
        const double beta = next / err;
        for (int i = 0; i < n; ++i) lv.p[size_t(i)] = lv.z[size_t(i)] + beta * lv.p[size_t(i)];
        err = next;
    }
}

void solveCoarseDirect(FlexMgLevel& lv, const double* __restrict rhs, double* __restrict u) {
    if (!lv.choleskyReady) { solveCoarseExactCg(lv, rhs, u); return; }
    const int n = lv.grid->cells;
    const size_t ns = size_t(n);
    const double* __restrict area = lv.grid->area.data();
    const double* __restrict L = lv.cholL.data();
    const double* __restrict invD = lv.cholInvDiag.data();
    double* __restrict y = lv.z.data();
    for (int i = 0; i < n; ++i) {
        const double* __restrict Li = L + size_t(i) * ns;
        double sum = area[i] * rhs[i];
        for (int k = 0; k < i; ++k) sum -= Li[k] * y[k];
        y[i] = sum * invD[i];
    }
    for (int i = n - 1; i >= 0; --i) {
        const double ui = y[i] * invD[i];
        u[i] = ui;
        const double* __restrict Li = L + size_t(i) * ns;
        for (int k = 0; k < i; ++k) y[k] -= Li[k] * ui;
    }
}

void vcycleSerial(FlexMultigridHierarchy& mg, size_t idx, const double* __restrict rhs,
                  double* __restrict u, bool preSmooth0Done) {
    FlexMgLevel& lv = mg.levels[idx];
    if (idx + 1 >= mg.levels.size()) { solveCoarseDirect(lv, rhs, u); return; }
    const int nf = lv.grid->cells;
    FlexMgLevel& coarse = mg.levels[idx + 1];
    const int nc = coarse.grid->cells;
    if (!preSmooth0Done) {
        const double* __restrict invD = lv.invDiag.data();
        for (int i = 0; i < nf; ++i) u[i] = FlexSmootherOmega * invD[i] * rhs[i];
    }
    applyLevelPass1(lv, u, lv.tmp.data(), 0, nf);
    detail::flexSmoothPass2Range(lv, rhs, u, lv.tmp.data(), nullptr, false, 0, nf);
    applyLevelPass1(lv, u, lv.tmp.data(), 0, nf);
    detail::flexResidualPass2Range(lv, rhs, u, lv.tmp.data(), lv.res.data(), 0, nf);
    detail::flexRestrictRange(lv, coarse, 0, nc);
    vcycleSerial(mg, idx + 1, coarse.rhs.data(), coarse.u.data(), false);
    detail::flexProlongRange(lv, coarse, u, 0, nf);
    applyLevelPass1(lv, u, lv.tmp.data(), 0, nf);
    detail::flexSmoothPass2Range(lv, rhs, u, lv.tmp.data(), nullptr, false, 0, nf);
    applyLevelPass1(lv, u, lv.tmp.data(), 0, nf);
    detail::flexSmoothPass2Range(lv, rhs, u, lv.tmp.data(), nullptr, false, 0, nf);
}

void vcycleTeamRecurse(FlexMultigridHierarchy& mg, size_t idx, const double* __restrict rhs, double* __restrict u,
                       const double* __restrict areaFine, double* __restrict partialDot, bool preSmooth0Done,
                       int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
    FlexMgLevel& lv = mg.levels[idx];
    const int nf = lv.grid->cells;
    if (nf < FlexMgTeamParallelCells || idx + 1 >= mg.levels.size()) {
        if (tid == 0) {
            vcycleSerial(mg, idx, rhs, u, preSmooth0Done);
            if (idx == 0 && partialDot) {
                const int bs = rheology::lidBlockSize(nf), blocks = rheology::lidBlockCount(nf);
                for (int bi = 0; bi < blocks; ++bi) {
                    const int first = bi * bs, last = std::min(first + bs, nf);
                    double acc = 0.0;
                    for (int i = first; i < last; ++i) acc += areaFine[i] * rhs[i] * u[i];
                    partialDot[size_t(bi)] = acc;
                }
            }
        }
        barrier.sync(teamSize);
        return;
    }

    FlexMgLevel& coarse = mg.levels[idx + 1];
    const int nc = coarse.grid->cells;
    if (!preSmooth0Done) {
        const double* __restrict invD = lv.invDiag.data();
        rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) {
            for (int i = b; i < e; ++i) u[i] = FlexSmootherOmega * invD[i] * rhs[i];
        });
        barrier.sync(teamSize);
    }
    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) { applyLevelPass1(lv, u, lv.tmp.data(), b, e); });
    barrier.sync(teamSize);
    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) { detail::flexSmoothPass2Range(lv, rhs, u, lv.tmp.data(), nullptr, false, b, e); });
    barrier.sync(teamSize);
    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) { applyLevelPass1(lv, u, lv.tmp.data(), b, e); });
    barrier.sync(teamSize);
    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) { detail::flexResidualPass2Range(lv, rhs, u, lv.tmp.data(), lv.res.data(), b, e); });
    barrier.sync(teamSize);

    if (nc >= FlexMgTeamParallelCells) {
        rheology::forLidBlocksTeam(nc, tid, teamSize, [&](int, int b, int e) { detail::flexRestrictRange(lv, coarse, b, e); });
        barrier.sync(teamSize);
        vcycleTeamRecurse(mg, idx + 1, coarse.rhs.data(), coarse.u.data(), nullptr, nullptr, false, tid, teamSize, barrier);
    } else {
        if (tid == 0) {
            detail::flexRestrictRange(lv, coarse, 0, nc);
            vcycleSerial(mg, idx + 1, coarse.rhs.data(), coarse.u.data(), false);
        }
        barrier.sync(teamSize);
    }

    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) { detail::flexProlongRange(lv, coarse, u, b, e); });
    barrier.sync(teamSize);
    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) { applyLevelPass1(lv, u, lv.tmp.data(), b, e); });
    barrier.sync(teamSize);
    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) { detail::flexSmoothPass2Range(lv, rhs, u, lv.tmp.data(), nullptr, false, b, e); });
    barrier.sync(teamSize);
    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int, int b, int e) { applyLevelPass1(lv, u, lv.tmp.data(), b, e); });
    barrier.sync(teamSize);
    const bool doDot = (idx == 0 && partialDot != nullptr);
    rheology::forLidBlocksTeam(nf, tid, teamSize, [&](int block, int b, int e) {
        const double acc = detail::flexSmoothPass2Range(lv, rhs, u, lv.tmp.data(), areaFine, doDot, b, e);
        if (doDot) partialDot[size_t(block)] = acc;
    });
    barrier.sync(teamSize);
}

} // namespace

void applyFlexVcycleTeam(FlexMultigridHierarchy& mg, const double* rhsFine, double* outFine,
                         const double* areaFine, double* partialDot, bool preSmooth0Done,
                         int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
    vcycleTeamRecurse(mg, 0, rhsFine, outFine, areaFine, partialDot, preSmooth0Done, tid, teamSize, barrier);
}

void applyFlexVcycle(FlexMultigridHierarchy& mg, std::span<const double> rhsFine,
                     std::span<double> outFine, core::Workers* workers) {
    const int n = mg.levels[0].grid->cells;
    if (workers && n >= FlexMgTeamParallelCells) {
        const int maxP = std::min(8, int(workers->threads()) + 1);
        workers->runTeam(maxP, [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
            vcycleTeamRecurse(mg, 0, rhsFine.data(), outFine.data(), nullptr, nullptr, false, tid, teamSize, barrier);
        });
    } else {
        vcycleSerial(mg, 0, rhsFine.data(), outFine.data(), false);
    }
}

} // namespace derivean::isostasy
