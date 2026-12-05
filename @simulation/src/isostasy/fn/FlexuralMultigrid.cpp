#include "isostasy/fn/FlexuralMultigrid.hpp"

#include "core/service/Workers.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::isostasy {
namespace {

constexpr double SmootherOmega = 0.45; // < 2 / rho(D^{-1} A) (~0.62 for 4th-order biharmonic) -> strictly SPD

void applyLevelOp(const FlexMgLevel& lv, const double* in, double* tmp, double* out, core::Workers* workers) {
    const int n = lv.grid->cells;
    const auto& wArr = lv.useBroken ? lv.weights : lv.baseWeights;
    const auto* nbrPtr = lv.nbrs.data();
    const auto* wPtr = wArr.data();
    const double* invA = lv.invArea.data();
    const double* rig = lv.rigidity.data();
    const double* k = lv.kNorm.data();

    auto pass1 = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto& nb = nbrPtr[i];
            const auto& w = wPtr[i];
            const double ci = in[i];
            const double s = w[0] * (in[nb[0]] - ci) + w[1] * (in[nb[1]] - ci) + w[2] * (in[nb[2]] - ci)
                           + w[3] * (in[nb[3]] - ci) + w[4] * (in[nb[4]] - ci) + w[5] * (in[nb[5]] - ci);
            tmp[i] = rig[i] * (s * invA[i]);
        }
    };
    auto pass2 = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto& nb = nbrPtr[i];
            const auto& w = wPtr[i];
            const double si = tmp[i];
            const double s = w[0] * (tmp[nb[0]] - si) + w[1] * (tmp[nb[1]] - si) + w[2] * (tmp[nb[2]] - si)
                           + w[3] * (tmp[nb[3]] - si) + w[4] * (tmp[nb[4]] - si) + w[5] * (tmp[nb[5]] - si);
            out[i] = k[i] * in[i] + s * invA[i];
        }
    };
    if (workers && n >= 2048) {
        workers->parallelFor(n, pass1, 256);
        workers->parallelFor(n, pass2, 256);
    } else {
        pass1(0, n);
        pass2(0, n);
    }
}

void smoothJacobi(FlexMgLevel& lv, bool zeroInitial, core::Workers* workers) {
    const int n = lv.grid->cells;
    if (zeroInitial) {
        auto s0 = [&](int b, int e) {
            for (int i = b; i < e; ++i) lv.u[size_t(i)] = SmootherOmega * lv.invDiag[size_t(i)] * lv.rhs[size_t(i)];
        };
        if (workers && n >= 2048) workers->parallelFor(n, s0, 256); else s0(0, n);
    } else {
        applyLevelOp(lv, lv.u.data(), lv.tmp.data(), lv.ap.data(), workers);
        auto s1 = [&](int b, int e) {
            for (int i = b; i < e; ++i)
                lv.u[size_t(i)] += SmootherOmega * lv.invDiag[size_t(i)] * (lv.rhs[size_t(i)] - lv.ap[size_t(i)]);
        };
        if (workers && n >= 2048) workers->parallelFor(n, s1, 256); else s1(0, n);
    }
}

void solveCoarseExactCg(FlexMgLevel& lv) {
    const int n = lv.grid->cells;
    const double* area = lv.grid->area.data();
    lv.u.assign(size_t(n), 0.0);
    double err = 0.0, rhsScale = 0.0;
    for (int i = 0; i < n; ++i) {
        const size_t ui = size_t(i);
        lv.res[ui] = lv.rhs[ui];
        lv.z[ui] = lv.res[ui] * lv.invDiag[ui];
        lv.p[ui] = lv.z[ui];
        err += area[ui] * lv.res[ui] * lv.z[ui];
        rhsScale += area[ui] * lv.rhs[ui] * lv.rhs[ui] * lv.invDiag[ui];
    }
    const double target = rhsScale * 1.0e-20;
    for (int it = 0; it < 128 && err > target && std::isfinite(err); ++it) {
        applyLevelOp(lv, lv.p.data(), lv.tmp.data(), lv.ap.data(), nullptr);
        double denom = 0.0;
        for (int i = 0; i < n; ++i) denom += area[size_t(i)] * lv.p[size_t(i)] * lv.ap[size_t(i)];
        if (!(denom > 0.0)) break;
        const double alpha = err / denom;
        double next = 0.0;
        for (int i = 0; i < n; ++i) {
            const size_t ui = size_t(i);
            lv.u[ui] += alpha * lv.p[ui];
            lv.res[ui] -= alpha * lv.ap[ui];
            lv.z[ui] = lv.res[ui] * lv.invDiag[ui];
            next += area[ui] * lv.res[ui] * lv.z[ui];
        }
        const double beta = next / err;
        for (int i = 0; i < n; ++i) lv.p[size_t(i)] = lv.z[size_t(i)] + beta * lv.p[size_t(i)];
        err = next;
    }
}

void vcycleRecurse(FlexMultigridHierarchy& mg, size_t idx, core::Workers* workers) {
    FlexMgLevel& lv = mg.levels[idx];
    if (idx + 1 >= mg.levels.size()) {
        solveCoarseExactCg(lv);
        return;
    }
    FlexMgLevel& coarse = mg.levels[idx + 1];
    // 2 pre-smoothing damped Jacobi sweeps (symmetric with 2 post-smoothing sweeps -> SPD M^{-1}).
    smoothJacobi(lv, true, workers);
    smoothJacobi(lv, false, workers);
    applyLevelOp(lv, lv.u.data(), lv.tmp.data(), lv.ap.data(), workers);
    const int nf = lv.grid->cells, nc = coarse.grid->cells;
    auto evalRes = [&](int b, int e) {
        for (int i = b; i < e; ++i) lv.res[size_t(i)] = lv.rhs[size_t(i)] - lv.ap[size_t(i)];
    };
    if (workers && nf >= 2048) workers->parallelFor(nf, evalRes, 256); else evalRes(0, nf);

    // Exact area-weighted adjoint restriction R = A_c^{-1} P^T A_f (gather per coarse vertex -> bit-exact).
    const auto& fArea = lv.grid->area;
    const auto& cDeg = coarse.grid->degree;
    auto restrictFn = [&](int b, int e) {
        for (int i = b; i < e; ++i) {
            const size_t ui = size_t(i);
            double acc = fArea[ui] * lv.res[ui];
            const auto& mids = lv.coarseChildMids[ui];
            for (int k = 0; k < cDeg[ui]; ++k) acc += 0.5 * fArea[size_t(mids[size_t(k)])] * lv.res[size_t(mids[size_t(k)])];
            coarse.rhs[ui] = acc * coarse.invArea[ui];
        }
    };
    if (workers && nc >= 2048) workers->parallelFor(nc, restrictFn, 256); else restrictFn(0, nc);

    vcycleRecurse(mg, idx + 1, workers);

    // Exact linear prolongation u_f += P u_c.
    auto prolongFn = [&](int b, int e) {
        for (int i = b; i < e; ++i) {
            if (i < nc) lv.u[size_t(i)] += coarse.u[size_t(i)];
            else {
                const auto [p0, p1] = lv.midParents[size_t(i - nc)];
                lv.u[size_t(i)] += 0.5 * (coarse.u[size_t(p0)] + coarse.u[size_t(p1)]);
            }
        }
    };
    if (workers && nf >= 2048) workers->parallelFor(nf, prolongFn, 256); else prolongFn(0, nf);

    smoothJacobi(lv, false, workers);
    smoothJacobi(lv, false, workers);
}

} // namespace

void applyFlexVcycle(FlexMultigridHierarchy& mg, std::span<const double> rhsFine,
                     std::span<double> outFine, core::Workers* workers) {
    auto& f0 = mg.levels[0];
    std::copy_n(rhsFine.data(), rhsFine.size(), f0.rhs.data());
    vcycleRecurse(mg, 0, workers);
    std::copy_n(f0.u.data(), outFine.size(), outFine.data());
}

} // namespace derivean::isostasy
