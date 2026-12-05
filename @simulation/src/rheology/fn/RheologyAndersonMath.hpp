#pragma once

#include "rheology/fn/RheologyInternal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::rheology {

inline constexpr int andersonGramTriIndex(int s1, int s2) {
    constexpr int M = RheologyWorkspace::MaxAnderson;
    return M + (s1 * (2 * M - 1 - s1)) / 2 + s2;
}

inline constexpr int andersonGramSymIndex(int a, int b) {
    return a <= b ? andersonGramTriIndex(a, b) : andersonGramTriIndex(b, a);
}

template <std::size_t N>
inline bool solveSmallLeastSquares(int m, std::array<std::array<double, N>, N> A,
                                   std::array<double, N> b, std::array<double, N>& x) {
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
        const double invDiag = 1.0 / A[std::size_t(col)][std::size_t(col)];
        for (int row = col + 1; row < m; ++row) {
            const double f = A[std::size_t(row)][std::size_t(col)] * invDiag;
            for (int k = col + 1; k < m; ++k) A[std::size_t(row)][std::size_t(k)] -= f * A[std::size_t(col)][std::size_t(k)];
            b[std::size_t(row)] -= f * b[std::size_t(col)];
        }
    }
    for (int row = m - 1; row >= 0; --row) {
        double rhs = b[std::size_t(row)];
        for (int k = row + 1; k < m; ++k) rhs -= A[std::size_t(row)][std::size_t(k)] * x[std::size_t(k)];
        x[std::size_t(row)] = rhs / A[std::size_t(row)][std::size_t(row)];
    }
    return true;
}

// Reduces fixed-block slot-order Gram accumulations in ascending block order, permutes the
// tiny aaCount x aaCount system into chronological Anderson order, and solves with Tikhonov safeguard.
inline bool solveAndersonGramWeights(int blocks, const AndersonState& aa,
                                     const std::vector<std::array<double, RheologyWorkspace::GramEntries>>& gramBlocks,
                                     std::array<double, RheologyWorkspace::MaxAnderson>& gamma) {
    constexpr int AndersonM = RheologyWorkspace::MaxAnderson;
    constexpr int GramEntries = RheologyWorkspace::GramEntries;
    const int aaCount = aa.count;
    std::array<double, AndersonM> totalRhs{};
    std::array<double, GramEntries> totalGram{};
    for (int b = 0; b < blocks; ++b) {
        const auto& gb = gramBlocks[std::size_t(b)];
        for (int s = 0; s < aaCount; ++s) totalRhs[std::size_t(s)] += gb[std::size_t(s)];
        for (int s1 = 0; s1 < aaCount; ++s1) {
            int idx = andersonGramTriIndex(s1, s1);
            for (int s2 = s1; s2 < aaCount; ++s2) {
                totalGram[std::size_t(idx)] += gb[std::size_t(idx)];
                ++idx;
            }
        }
    }
    std::array<std::array<double, AndersonM>, AndersonM> gram{};
    std::array<double, AndersonM> rhs{};
    for (int r = 0; r < aaCount; ++r) {
        const int sr = aa.order[std::size_t(r)];
        rhs[std::size_t(r)] = totalRhs[std::size_t(sr)];
        for (int c = r; c < aaCount; ++c) {
            const int sc = aa.order[std::size_t(c)];
            const double v = totalGram[std::size_t(andersonGramSymIndex(sr, sc))];
            gram[std::size_t(r)][std::size_t(c)] = v;
            gram[std::size_t(c)][std::size_t(r)] = v;
        }
    }
    double trace = 0.0;
    for (int r = 0; r < aaCount; ++r) trace += gram[std::size_t(r)][std::size_t(r)];
    const double traceScale = std::max(1.0e-30, trace / double(aaCount));
    // Adaptive Tikhonov safeguard (Walker & Ni 2011; Pollock et al. 2019).
    for (double regScale : {1.0e-10, 1.0e-7, 1.0e-5, 1.0e-3, 1.0e-1, 1.0, 10.0}) {
        auto regGram = gram;
        const double reg = regScale * traceScale;
        for (int r = 0; r < aaCount; ++r) regGram[std::size_t(r)][std::size_t(r)] += reg;
        if (solveSmallLeastSquares(aaCount, regGram, rhs, gamma)) {
            double gammaNorm = 0.0;
            for (int r = 0; r < aaCount; ++r) gammaNorm += std::abs(gamma[std::size_t(r)]);
            if (std::isfinite(gammaNorm) && gammaNorm < 12.0) return true;
        }
    }
    return false;
}

} // namespace derivean::rheology
