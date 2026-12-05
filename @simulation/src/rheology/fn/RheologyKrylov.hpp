// Small dense Krylov / Hessenberg Givens & Levenberg-Marquardt trust-region helpers
// (Saad & Schultz 1986; Knoll & Keyes 2004; Marquardt 1963).
#pragma once

#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::rheology {

inline double krylovDot(int n, core::Workers* workPool, const std::vector<double>& a,
                        const std::vector<double>& b, std::vector<double>& partial) {
    forLidBlocks(n, workPool, [&](int block, int first, int last) {
        double s = 0.0;
        for (int i = first; i < last; ++i) s += a[std::size_t(i)] * b[std::size_t(i)];
        partial[std::size_t(block)] = s;
    });
    double total = 0.0;
    for (double v : partial) total += v;
    return total;
}

inline double krylovMaxAbs(int n, core::Workers* workPool, const std::vector<double>& a,
                           std::vector<double>& partial) {
    forLidBlocks(n, workPool, [&](int block, int first, int last) {
        double m = 0.0;
        for (int i = first; i < last; ++i) m = std::max(m, std::abs(a[std::size_t(i)]));
        partial[std::size_t(block)] = m;
    });
    double peak = 0.0;
    for (double v : partial) peak = std::max(peak, v);
    return peak;
}

template <std::size_t M>
inline double orthogonalizeKrylovColumn(int n, int j, core::Workers* workers, core::Workers* workPool,
                                        std::vector<double>& wVec, std::vector<std::vector<double>>& krylovV,
                                        std::array<std::array<double, M>, M + 1>& H,
                                        std::vector<double>& partial) {
    for (int passGs = 0; passGs < 2; ++passGs) {
        for (int i = 0; i <= j; ++i) {
            const double hij = krylovDot(n, workPool, wVec, krylovV[std::size_t(i)], partial);
            H[std::size_t(i)][std::size_t(j)] += hij;
            const auto& vi = krylovV[std::size_t(i)];
            forLidBlocks(n, workers && n >= 2048 ? workers : nullptr, [&](int, int first, int last) {
                for (int k = first; k < last; ++k) wVec[std::size_t(k)] -= hij * vi[std::size_t(k)];
            });
        }
    }
    const double hNext = std::sqrt(krylovDot(n, workPool, wVec, wVec, partial));
    H[std::size_t(j + 1)][std::size_t(j)] = hNext;
    if (hNext > 1.0e-14) {
        const double invH = 1.0 / hNext;
        auto& vNext = krylovV[std::size_t(j + 1)];
        forLidBlocks(n, workers && n >= 2048 ? workers : nullptr, [&](int, int first, int last) {
            for (int k = first; k < last; ++k) vNext[std::size_t(k)] = wVec[std::size_t(k)] * invH;
        });
    }
    return hNext;
}

template <std::size_t M>
inline bool applyGivensColumn(int j, double hNext, std::array<std::array<double, M>, M + 1>& H,
                              std::array<double, M + 1>& g, std::array<double, M>& cs,
                              std::array<double, M>& sn) {
    for (int i = 0; i < j; ++i) {
        const double tmp = cs[std::size_t(i)] * H[std::size_t(i)][std::size_t(j)]
                         + sn[std::size_t(i)] * H[std::size_t(i + 1)][std::size_t(j)];
        H[std::size_t(i + 1)][std::size_t(j)] = -sn[std::size_t(i)] * H[std::size_t(i)][std::size_t(j)]
                                               + cs[std::size_t(i)] * H[std::size_t(i + 1)][std::size_t(j)];
        H[std::size_t(i)][std::size_t(j)] = tmp;
    }
    const double hjj = H[std::size_t(j)][std::size_t(j)];
    const double r = std::sqrt(hjj * hjj + hNext * hNext);
    if (!(r > 1.0e-18)) return false;
    cs[std::size_t(j)] = hjj / r;
    sn[std::size_t(j)] = hNext / r;
    H[std::size_t(j)][std::size_t(j)] = r;
    H[std::size_t(j + 1)][std::size_t(j)] = 0.0;
    g[std::size_t(j + 1)] = -sn[std::size_t(j)] * g[std::size_t(j)];
    g[std::size_t(j)] = cs[std::size_t(j)] * g[std::size_t(j)];
    return true;
}

template <std::size_t M>
inline bool solveHessenbergTrustRegion(int m, const std::array<std::array<double, M>, M + 1>& R,
                                       const std::array<double, M + 1>& g, double muSq,
                                       std::array<double, M>& y) {
    if (muSq <= 0.0) {
        for (int i = m - 1; i >= 0; --i) {
            double rhs = g[std::size_t(i)];
            for (int k = i + 1; k < m; ++k) rhs -= R[std::size_t(i)][std::size_t(k)] * y[std::size_t(k)];
            const double diag = R[std::size_t(i)][std::size_t(i)];
            if (!(std::abs(diag) > 1.0e-18)) return false;
            y[std::size_t(i)] = rhs / diag;
        }
        return true;
    }
    std::array<std::array<double, M>, M> A{};
    std::array<double, M> b{};
    for (int r = 0; r < m; ++r) {
        double br = 0.0;
        for (int k = 0; k <= r; ++k) br += R[std::size_t(k)][std::size_t(r)] * g[std::size_t(k)];
        b[std::size_t(r)] = br;
        for (int c = r; c < m; ++c) {
            double s = (r == c) ? muSq : 0.0;
            for (int k = 0; k <= r; ++k) s += R[std::size_t(k)][std::size_t(r)] * R[std::size_t(k)][std::size_t(c)];
            A[std::size_t(r)][std::size_t(c)] = A[std::size_t(c)][std::size_t(r)] = s;
        }
    }
    for (int col = 0; col < m; ++col) {
        int piv = col;
        double best = std::abs(A[std::size_t(col)][std::size_t(col)]);
        for (int row = col + 1; row < m; ++row) {
            const double v = std::abs(A[std::size_t(row)][std::size_t(col)]);
            if (v > best) { best = v; piv = row; }
        }
        if (!(best > 1.0e-18)) return false;
        if (piv != col) {
            std::swap(A[std::size_t(col)], A[std::size_t(piv)]);
            std::swap(b[std::size_t(col)], b[std::size_t(piv)]);
        }
        const double invD = 1.0 / A[std::size_t(col)][std::size_t(col)];
        for (int row = col + 1; row < m; ++row) {
            const double f = A[std::size_t(row)][std::size_t(col)] * invD;
            for (int k = col + 1; k < m; ++k) A[std::size_t(row)][std::size_t(k)] -= f * A[std::size_t(col)][std::size_t(k)];
            b[std::size_t(row)] -= f * b[std::size_t(col)];
        }
    }
    for (int row = m - 1; row >= 0; --row) {
        double rhs = b[std::size_t(row)];
        for (int k = row + 1; k < m; ++k) rhs -= A[std::size_t(row)][std::size_t(k)] * y[std::size_t(k)];
        y[std::size_t(row)] = rhs / A[std::size_t(row)][std::size_t(row)];
    }
    return true;
}

} // namespace derivean::rheology
