#include "rheology/fn/RheologyInternal.hpp"

#include "core/fn/Approx.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace derivean::rheology {
namespace {

template <std::size_t N>
bool solveSmallLeastSquares(int m, std::array<std::array<double, N>, N> A,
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

} // namespace

double applyAndersonStep(int n, int blocks, int pass, double error, double prevError,
                         int passesSinceBest, std::span<const float> cellErrorSq,
                         int& aaCount, std::array<int, RheologyWorkspace::MaxAnderson>& aaOrder,
                         core::Workers* workers, core::Workers* workPool, RheologyWorkspace& ws) {
    constexpr int AndersonM = RheologyWorkspace::MaxAnderson;
    constexpr int GramEntries = RheologyWorkspace::GramEntries;
    bool usedAnderson = false;
    std::array<double, AndersonM> gamma{};
    const bool spike = error > 2.5 * prevError;
    // Keep Anderson continuously active while bestError improves; only interleave 2 safeguarded-secant
    // smoothing steps after a 40-pass stall (Walker & Ni 2011; Spiegelman et al. 2016; Pollock et al. 2019).
    const bool allowAnderson = (passesSinceBest < 40) || ((pass % 48) >= 2);
    const bool useResidualWeights = (pass >= 24) && (int(cellErrorSq.size()) == n);
    int lastSlot = -1;
    if (pass >= 2) {
        int slot = 0;
        if (aaCount == AndersonM) {
            slot = aaOrder[0];
            for (int h = 0; h + 1 < AndersonM; ++h) aaOrder[std::size_t(h)] = aaOrder[std::size_t(h + 1)];
            aaOrder[AndersonM - 1] = slot;
        } else {
            slot = aaOrder[std::size_t(aaCount)];
            ++aaCount;
        }
        lastSlot = slot;
        forLidBlocks(n, workPool, [&](int block, int first, int last) {
            std::array<double, GramEntries> acc{};
            for (int i = first; i < last; ++i) {
                const bool valid = ws.lengthSquared[std::size_t(i)] > 0.0 && ws.updated[std::size_t(i)] > 0.0;
                const bool moved = valid && ws.updated[std::size_t(i)] != ws.lengthSquared[std::size_t(i)];
                if (!ws.aaActive[std::size_t(i)]) {
                    if (!moved) continue;
                    ws.aaActive[std::size_t(i)] = 1;
                    ws.aaX[std::size_t(i)] = {};
                    ws.aaF[std::size_t(i)] = {};
                    ws.aaPrevX[std::size_t(i)] = ws.aaLogX[std::size_t(i)];
                    ws.aaPrevF[std::size_t(i)] = 0.0;
                }
                auto& xRow = ws.aaX[std::size_t(i)];
                auto& fVec = ws.aaF[std::size_t(i)];
                double fp = 0.0;
                if (valid) {
                    const double xk = ws.aaLogX[std::size_t(i)];
                    fp = !moved ? 0.0 : (core::approx::log(ws.updated[std::size_t(i)]) - xk);
                    xRow[std::size_t(slot)] = xk - ws.aaPrevX[std::size_t(i)];
                    fVec[std::size_t(slot)] = fp - ws.aaPrevF[std::size_t(i)];
                    ws.aaPrevX[std::size_t(i)] = xk;
                    ws.aaPrevF[std::size_t(i)] = fp;
                } else {
                    xRow[std::size_t(slot)] = fVec[std::size_t(slot)] = 0.0;
                    ws.aaPrevX[std::size_t(i)] = ws.aaPrevF[std::size_t(i)] = 0.0;
                }
                if (!spike && allowAnderson) {
                    const double cellW = useResidualWeights
                        ? (1.0 + std::min(1.0e4, double(cellErrorSq[std::size_t(i)])))
                        : 1.0;
                    double fRow[AndersonM];
                    for (int r = 0; r < aaCount; ++r) fRow[r] = fVec[std::size_t(aaOrder[std::size_t(r)])];
                    int idx = 0;
                    const double wFp = cellW * fp;
                    for (int r = 0; r < aaCount; ++r) acc[std::size_t(idx++)] += fRow[r] * wFp;
                    for (int r = 0; r < aaCount; ++r) {
                        const double wFr = cellW * fRow[r];
                        for (int c = r; c < aaCount; ++c) acc[std::size_t(idx++)] += wFr * fRow[c];
                    }
                }
            }
            ws.gramBlocks[std::size_t(block)] = acc;
        });

        if (!spike && allowAnderson) {
            std::array<double, GramEntries> total{};
            for (int b = 0; b < blocks; ++b)
                for (std::size_t k = 0; k < GramEntries; ++k) total[k] += ws.gramBlocks[std::size_t(b)][k];
            std::array<std::array<double, AndersonM>, AndersonM> gram{};
            std::array<double, AndersonM> rhs{};
            int idx = 0;
            for (int r = 0; r < aaCount; ++r) rhs[std::size_t(r)] = total[std::size_t(idx++)];
            for (int r = 0; r < aaCount; ++r) {
                for (int c = r; c < aaCount; ++c) {
                    gram[std::size_t(r)][std::size_t(c)] = total[std::size_t(idx)];
                    gram[std::size_t(c)][std::size_t(r)] = total[std::size_t(idx++)];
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
                    if (std::isfinite(gammaNorm) && gammaNorm < 12.0) { usedAnderson = true; break; }
                }
            }
        }
    } else {
        forRheologyCells(n, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                if (ws.lengthSquared[std::size_t(i)] > 0.0 && ws.updated[std::size_t(i)] > 0.0
                    && ws.updated[std::size_t(i)] != ws.lengthSquared[std::size_t(i)]) {
                    const double xk = ws.aaLogX[std::size_t(i)];
                    ws.aaActive[std::size_t(i)] = 1;
                    ws.aaX[std::size_t(i)] = {};
                    ws.aaF[std::size_t(i)] = {};
                    ws.aaPrevX[std::size_t(i)] = xk;
                    ws.aaPrevF[std::size_t(i)] = core::approx::log(ws.updated[std::size_t(i)]) - xk;
                }
            }
        });
    }

    const double beta = spike ? 0.50
        : (!allowAnderson ? 0.65
        : (pass >= 64 ? (error > prevError ? 0.65 : 0.85)
        : (error > prevError ? 0.60 : (usedAnderson && error < 10.0 && pass < 24 ? 1.0 : 0.80))));
    const double stepBound = 2.5;
    ws.deltaSqBlocks.assign(std::size_t(blocks), 0.0);
    if (usedAnderson) {
        forLidBlocks(n, workPool, [&](int block, int first, int last) {
            double sumSq = 0.0;
            for (int i = first; i < last; ++i) {
                if (!ws.aaActive[std::size_t(i)]) continue;
                if (ws.lengthSquared[std::size_t(i)] > 0.0 && ws.updated[std::size_t(i)] > 0.0) {
                    const double prevLog = ws.aaPrevX[std::size_t(i)];
                    const double fVal = ws.aaPrevF[std::size_t(i)];
                    double nextLog = prevLog + beta * fVal;
                    const auto& xRow = ws.aaX[std::size_t(i)];
                    const auto& fVec = ws.aaF[std::size_t(i)];
                    for (int r = 0; r < aaCount; ++r) {
                        const int s = aaOrder[std::size_t(r)];
                        nextLog -= gamma[std::size_t(r)] * (xRow[std::size_t(s)] + beta * fVec[std::size_t(s)]);
                    }
                    double lo = std::min(prevLog, prevLog + fVal) - stepBound;
                    double hi = std::max(prevLog, prevLog + fVal) + stepBound;
                    if (lastSlot >= 0) {
                        const double dx = xRow[std::size_t(lastSlot)];
                        const double df = fVec[std::size_t(lastSlot)];
                        const double prevF = fVal - df;
                        if (fVal * prevF < 0.0 && dx * prevF > 0.0) {
                            const double margin = 0.20 * std::abs(dx);
                            lo = std::min(prevLog, prevLog - dx) + margin;
                            hi = std::max(prevLog, prevLog - dx) - margin;
                        } else if (fVal * prevF > 0.0 && (nextLog - prevLog) * fVal <= 0.25 * fVal * fVal) {
                            const double accel = std::abs(fVal) >= 0.95 * std::abs(prevF) ? 1.5 : beta;
                            nextLog = prevLog + std::clamp(accel * fVal, -stepBound, stepBound);
                        }
                    }
                    nextLog = std::clamp(nextLog, lo, hi);
                    ws.aaLogX[std::size_t(i)] = nextLog;
                    ws.updated[std::size_t(i)] = (nextLog == prevLog) ? ws.lengthSquared[std::size_t(i)] : core::approx::exp(nextLog);
                    const double d = nextLog - prevLog;
                    sumSq += d * d;
                }
            }
            ws.deltaSqBlocks[std::size_t(block)] = sumSq;
        });
    } else {
        if (spike) aaCount = 0;
        forLidBlocks(n, workPool, [&](int block, int first, int last) {
            double sumSq = 0.0;
            for (int i = first; i < last; ++i) {
                if (!ws.aaActive[std::size_t(i)]) continue;
                if (ws.lengthSquared[std::size_t(i)] > 0.0 && ws.updated[std::size_t(i)] > 0.0) {
                    const double prevLog = ws.aaPrevX[std::size_t(i)];
                    const double fVal = ws.aaPrevF[std::size_t(i)];
                    if (fVal == 0.0) {
                        ws.updated[std::size_t(i)] = ws.lengthSquared[std::size_t(i)];
                    } else {
                        double step = beta * fVal;
                        if (lastSlot >= 0) {
                            const double dx = ws.aaX[std::size_t(i)][std::size_t(lastSlot)];
                            const double df = ws.aaF[std::size_t(i)][std::size_t(lastSlot)];
                            const double prevF = fVal - df;
                            if (fVal * prevF < 0.0 && dx * prevF > 0.0 && std::abs(df) > 1.0e-18) {
                                const double frac = std::clamp(std::abs(fVal) / (std::abs(fVal) + std::abs(prevF)), 0.15, 0.85);
                                step = -dx * frac;
                            } else if (fVal * prevF > 0.0 && std::abs(fVal) >= 0.95 * std::abs(prevF)) {
                                step = std::clamp(1.5 * fVal, -stepBound, stepBound);
                            }
                        }
                        const double nextLog = prevLog + std::clamp(step, -stepBound, stepBound);
                        ws.aaLogX[std::size_t(i)] = nextLog;
                        ws.updated[std::size_t(i)] = core::approx::exp(nextLog);
                        const double d = nextLog - prevLog;
                        sumSq += d * d;
                    }
                }
            }
            ws.deltaSqBlocks[std::size_t(block)] = sumSq;
        });
    }
    double totalSq = 0.0;
    for (double sq : ws.deltaSqBlocks) totalSq += sq;
    return std::sqrt(totalSq / double(std::max(1, n)));
}

} // namespace derivean::rheology
