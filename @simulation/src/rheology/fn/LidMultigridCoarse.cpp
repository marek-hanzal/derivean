// Direct L0 (24x24) Cholesky factorization/solve and AoSoA-4 float32 Chebyshev smoother, residual,
// restriction, and prolongation kernels. Brandt (1977), Trottenberg et al. (2001).
#include "rheology/fn/LidMultigridInternal.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::rheology {
namespace {

template<class VecIn, class VecOut>
void solveL0CholeskyImpl(const std::array<double, 24 * 24>& L, std::span<const VecIn> rhs,
                         std::span<VecOut> out) {
    double y[24];
    for (int i = 0; i < 12; ++i) {
        y[2 * i] = double(rhs[size_t(i)].x);
        y[2 * i + 1] = double(rhs[size_t(i)].y);
    }
    for (int i = 0; i < 24; ++i) {
        double s = y[i];
        for (int k = 0; k < i; ++k) s -= L[size_t(i) * 24 + size_t(k)] * y[k];
        y[i] = s / L[size_t(i) * 24 + size_t(i)];
    }
    for (int i = 23; i >= 0; --i) {
        double s = y[i];
        for (int k = i + 1; k < 24; ++k) s -= L[size_t(k) * 24 + size_t(i)] * y[k];
        y[i] = s / L[size_t(i) * 24 + size_t(i)];
    }
    for (int i = 0; i < 12; ++i)
        out[size_t(i)] = {decltype(out[0].x)(y[2 * i]), decltype(out[0].y)(y[2 * i + 1])};
}

} // namespace

void factorL0Cholesky(const grid::IcoGrid& l0, std::span<const Block2x2> diag, std::span<const Block2x2> edges,
                      std::array<double, 24 * 24>& L, bool& factored) {
    L.fill(0.0);
    for (int i = 0; i < 12; ++i) {
        const Block2x2& d = diag[size_t(i)];
        const int r = 2 * i;
        L[size_t(r) * 24 + size_t(r)] = d.xx;
        L[size_t(r + 1) * 24 + size_t(r)] = 0.5 * (d.xy + d.yx);
        L[size_t(r + 1) * 24 + size_t(r + 1)] = d.yy;
    }
    for (size_t e = 0; e < l0.edges.size(); ++e) {
        const int u = l0.edges[e].left;
        const int v = l0.edges[e].right; // u < v guaranteed by IcoGrid
        const Block2x2& b = edges[e];
        const int rv = 2 * v, cu = 2 * u;
        L[size_t(rv) * 24 + size_t(cu)] = b.xx;
        L[size_t(rv) * 24 + size_t(cu + 1)] = b.yx;
        L[size_t(rv + 1) * 24 + size_t(cu)] = b.xy;
        L[size_t(rv + 1) * 24 + size_t(cu + 1)] = b.yy;
    }
    factored = true;
    for (int j = 0; j < 24; ++j) {
        double sum = L[size_t(j) * 24 + size_t(j)];
        for (int k = 0; k < j; ++k) {
            const double ljk = L[size_t(j) * 24 + size_t(k)];
            sum -= ljk * ljk;
        }
        if (!(sum > 0.0) || !std::isfinite(sum)) {
            factored = false;
            return;
        }
        const double diagVal = std::sqrt(sum);
        L[size_t(j) * 24 + size_t(j)] = diagVal;
        const double invDiag = 1.0 / diagVal;
        for (int i = j + 1; i < 24; ++i) {
            double s = L[size_t(i) * 24 + size_t(j)];
            for (int k = 0; k < j; ++k) s -= L[size_t(i) * 24 + size_t(k)] * L[size_t(j) * 24 + size_t(k)];
            L[size_t(i) * 24 + size_t(j)] = s * invDiag;
        }
    }
}

void solveL0Cholesky(const std::array<double, 24 * 24>& L, std::span<const TangentVector> rhs,
                     std::span<TangentVector> out) {
    solveL0CholeskyImpl(L, rhs, out);
}

void solveL0Cholesky(const std::array<double, 24 * 24>& L, std::span<const TangentVectorF32> rhs,
                     std::span<TangentVectorF32> out) {
    solveL0CholeskyImpl(L, rhs, out);
}

void spmvSmoothStepF32Range(int first, int last, const LidRow4F32* __restrict rows4,
                            const ColBlock2x2F32* __restrict invPtr,
                            const LidNbr4* __restrict nbr4,
                            const TangentVectorF32* __restrict bPtr,
                            const TangentVectorF32* __restrict uPtr,
                            TangentVectorF32* __restrict outPtr, float omega) {
    for (int i = first; i < last; i += 4) {
        const int g = i >> 2;
        TangentVectorF32 vals[4];
        applyLidRow4F32(rows4[g], nbr4[g], uPtr, i, vals);
        const int rem = std::min(4, last - i);
        for (int r = 0; r < rem; ++r) {
            const int idx = i + r;
            outPtr[idx] = uPtr[idx] + invPtr[idx].apply(bPtr[idx] - vals[r]) * omega;
        }
    }
}

double spmvSmoothStepToDoubleDotRange(int first, int last, const LidRow4F32* __restrict rows4,
                                      const ColBlock2x2F32* __restrict invPtr,
                                      const LidNbr4* __restrict nbr4,
                                      const TangentVectorF32* __restrict bPtr,
                                      const TangentVector* __restrict rhsPtr,
                                      const TangentVectorF32* __restrict uPtr,
                                      TangentVector* __restrict outPtr, float omega) {
    double acc = 0.0;
    for (int i = first; i < last; i += 4) {
        const int g = i >> 2;
        TangentVectorF32 vals[4];
        applyLidRow4F32(rows4[g], nbr4[g], uPtr, i, vals);
        const int rem = std::min(4, last - i);
        for (int r = 0; r < rem; ++r) {
            const int idx = i + r;
            const TangentVectorF32 ui = uPtr[idx] + invPtr[idx].apply(bPtr[idx] - vals[r]) * omega;
            const TangentVector outVal{double(ui.x), double(ui.y)};
            outPtr[idx] = outVal;
            acc += dot(rhsPtr[idx], outVal);
        }
    }
    return acc;
}

void spmvResidualF32Range(int first, int last, const LidRow4F32* __restrict rows4,
                          const LidNbr4* __restrict nbr4,
                          const TangentVectorF32* __restrict bPtr,
                          const TangentVectorF32* __restrict uPtr,
                          TangentVectorF32* __restrict resPtr) {
    for (int i = first; i < last; i += 4) {
        const int g = i >> 2;
        TangentVectorF32 vals[4];
        applyLidRow4F32(rows4[g], nbr4[g], uPtr, i, vals);
        const int rem = std::min(4, last - i);
        for (int r = 0; r < rem; ++r) {
            const int idx = i + r;
            resPtr[idx] = bPtr[idx] - vals[r];
        }
    }
}

void restrictLidMultigridLevel(const LidMultigridHierarchy& mg, LidMultigridWorkspace& ws,
                               int l, int first, int last) {
    const auto& tr = mg.transitions[size_t(l - 1)];
    const auto* __restrict resPtr = ws.levels[size_t(l)].res.data();
    auto* __restrict cbPtr = ws.levels[size_t(l - 1)].b.data();
    if (l - 1 >= 1) {
        auto* __restrict cTmpPtr = ws.levels[size_t(l - 1)].tmp.data();
        const auto* __restrict cInvPtr = ws.levels[size_t(l - 1)].invDiag.data();
        for (int c = first; c < last; ++c) {
            TangentVectorF32 sum = resPtr[c];
            const auto& rf = tr.restrictF32[size_t(c)];
            for (int k = 0; k < rf.deg; ++k) sum = sum + rf.rmuTF32[k].apply(resPtr[rf.midFine[k]]);
            cbPtr[c] = sum;
            cTmpPtr[c] = cInvPtr[c].apply(sum) * ChebOmega1;
        }
    } else {
        for (int c = first; c < last; ++c) {
            TangentVectorF32 sum = resPtr[c];
            const auto& rf = tr.restrictF32[size_t(c)];
            for (int k = 0; k < rf.deg; ++k) sum = sum + rf.rmuTF32[k].apply(resPtr[rf.midFine[k]]);
            cbPtr[c] = sum;
        }
    }
}

void prolongLidMultigridLevel(const LidMultigridHierarchy& mg, LidMultigridWorkspace& ws,
                              int l, int first, int last) {
    const int32_t coarseN = mg.gridAt(l - 1).cells;
    const auto& tr = mg.transitions[size_t(l - 1)];
    auto* __restrict uPtr = ws.levels[size_t(l)].u.data();
    const auto* __restrict cuPtr = ws.levels[size_t(l - 1)].u.data();
    const int cEnd = std::min(last, int(coarseN));
    for (int i = first; i < cEnd; ++i) uPtr[i] = uPtr[i] + cuPtr[i];
    const int mStart = std::max(first, int(coarseN));
    for (int i = mStart; i < last; ++i) {
        const auto& mp = tr.prolongF32[size_t(i - coarseN)];
        uPtr[i] = uPtr[i] + mp.ruF32.apply(cuPtr[mp.u]) + mp.rvF32.apply(cuPtr[mp.v]);
    }
}

} // namespace derivean::rheology
