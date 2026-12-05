// Contiguous slot-order Anderson acceleration with incremental unweighted per-block Gram reuse
// and persistent-team execution (Walker & Ni 2011; Pollock et al. 2019).
#include "rheology/fn/RheologyAndersonMath.hpp"

#include "core/fn/Approx.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::rheology {
namespace {

inline bool updateHistoryCell(int i, int slot, const double* __restrict curLen,
                              const double* __restrict nextLen, RheologyWorkspace& ws, double& fpOut) {
    const std::size_t idx = std::size_t(i);
    const double cur = curLen[idx];
    const double upd = nextLen[idx];
    const bool valid = cur > 0.0 && upd > 0.0;
    const bool moved = valid && upd != cur;
    if (!ws.aaActive[idx]) {
        if (!moved) return false;
        ws.aaActive[idx] = 1;
        ws.aaX[idx] = {};
        ws.aaF[idx] = {};
        ws.aaPrevX[idx] = ws.aaLogX[idx];
        ws.aaPrevF[idx] = 0.0;
    }
    auto& xRow = ws.aaX[idx];
    auto& fVec = ws.aaF[idx];
    double fp = 0.0;
    if (valid) {
        const double xk = ws.aaLogX[idx];
        fp = !moved ? 0.0 : (core::approx::log(upd) - xk);
        xRow[std::size_t(slot)] = xk - ws.aaPrevX[idx];
        fVec[std::size_t(slot)] = fp - ws.aaPrevF[idx];
        ws.aaPrevX[idx] = xk;
        ws.aaPrevF[idx] = fp;
    } else {
        xRow[std::size_t(slot)] = fVec[std::size_t(slot)] = 0.0;
        ws.aaPrevX[idx] = ws.aaPrevF[idx] = 0.0;
    }
    fpOut = fp;
    return true;
}

} // namespace

double applyAndersonStepTeam(int n, int blocks, int pass, double error, double prevError,
                             int passesSinceBest, std::span<const float> cellErrorSq,
                             AndersonState& aa, const double* __restrict curLen,
                             double* __restrict nextLen, RheologyWorkspace& ws,
                             int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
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
        if (aa.count == AndersonM) {
            slot = aa.order[0];
            for (int h = 0; h + 1 < AndersonM; ++h) aa.order[std::size_t(h)] = aa.order[std::size_t(h + 1)];
            aa.order[AndersonM - 1] = slot;
        } else {
            slot = aa.order[std::size_t(aa.count)];
            ++aa.count;
        }
        lastSlot = slot;
        aa.dirtyMask |= uint16_t(1u << slot);
        const int aaCount = aa.count;
        const bool computeGram = !spike && allowAnderson;
        const bool incremental = computeGram && !useResidualWeights && (aa.dirtyMask == uint16_t(1u << slot));
        const float* __restrict errPtr = useResidualWeights ? cellErrorSq.data() : nullptr;

        forLidBlocksTeamCyclic(n, tid, teamSize, [&](int block, int first, int last) {
            if (incremental) {
                std::array<double, AndersonM> rhsAcc{};
                std::array<double, AndersonM> colAcc{};
                for (int i = first; i < last; ++i) {
                    double fp = 0.0;
                    if (!updateHistoryCell(i, slot, curLen, nextLen, ws, fp)) continue;
                    const double* __restrict fv = ws.aaF[std::size_t(i)].data();
                    const double fSlot = fv[slot];
                    for (int s = 0; s < aaCount; ++s) {
                        const double fs = fv[s];
                        rhsAcc[std::size_t(s)] += fs * fp;
                        colAcc[std::size_t(s)] += fs * fSlot;
                    }
                }
                auto& gb = ws.gramBlocks[std::size_t(block)];
                for (int s = 0; s < aaCount; ++s) {
                    gb[std::size_t(s)] = rhsAcc[std::size_t(s)];
                    gb[std::size_t(andersonGramSymIndex(s, slot))] = colAcc[std::size_t(s)];
                }
            } else if (computeGram) {
                std::array<double, GramEntries> acc{};
                for (int i = first; i < last; ++i) {
                    double fp = 0.0;
                    if (!updateHistoryCell(i, slot, curLen, nextLen, ws, fp)) continue;
                    const double cellW = errPtr ? (1.0 + std::min(1.0e4, double(errPtr[i]))) : 1.0;
                    const double* __restrict fv = ws.aaF[std::size_t(i)].data();
                    const double wFp = cellW * fp;
                    for (int s = 0; s < aaCount; ++s) acc[std::size_t(s)] += fv[s] * wFp;
                    for (int s1 = 0; s1 < aaCount; ++s1) {
                        const double wF1 = cellW * fv[s1];
                        int idx = andersonGramTriIndex(s1, s1);
                        for (int s2 = s1; s2 < aaCount; ++s2) acc[std::size_t(idx++)] += wF1 * fv[s2];
                    }
                }
                ws.gramBlocks[std::size_t(block)] = acc;
            } else {
                for (int i = first; i < last; ++i) {
                    double fp = 0.0;
                    updateHistoryCell(i, slot, curLen, nextLen, ws, fp);
                }
            }
        });
        barrier.sync(teamSize);

        if (computeGram) {
            aa.dirtyMask = useResidualWeights ? uint16_t(0xFFFu) : uint16_t(0u);
            usedAnderson = solveAndersonGramWeights(blocks, aa, ws.gramBlocks, gamma);
        }
    } else {
        forLidBlocksTeamCyclic(n, tid, teamSize, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                const std::size_t idx = std::size_t(i);
                if (curLen[idx] > 0.0 && nextLen[idx] > 0.0 && nextLen[idx] != curLen[idx]) {
                    const double xk = ws.aaLogX[idx];
                    ws.aaActive[idx] = 1;
                    ws.aaX[idx] = {};
                    ws.aaF[idx] = {};
                    ws.aaPrevX[idx] = xk;
                    ws.aaPrevF[idx] = core::approx::log(nextLen[idx]) - xk;
                }
            }
        });
    }

    const double beta = spike ? 0.50
        : (!allowAnderson ? 0.65
        : (pass >= 64 ? (error > prevError ? 0.65 : 0.85)
        : (error > prevError ? 0.60 : (usedAnderson && error < 10.0 && pass < 24 ? 1.0 : 0.80))));
    const double stepBound = 2.5;
    if (usedAnderson) {
        const int aaCount = aa.count;
        forLidBlocksTeamCyclic(n, tid, teamSize, [&](int block, int first, int last) {
            double sumSq = 0.0;
            for (int i = first; i < last; ++i) {
                const std::size_t idx = std::size_t(i);
                if (!ws.aaActive[idx] || !(curLen[idx] > 0.0) || !(nextLen[idx] > 0.0)) continue;
                const double prevLog = ws.aaPrevX[idx];
                const double fVal = ws.aaPrevF[idx];
                double nextLog = prevLog + beta * fVal;
                const auto& xRow = ws.aaX[idx];
                const auto& fVec = ws.aaF[idx];
                for (int r = 0; r < aaCount; ++r) {
                    const int s = aa.order[std::size_t(r)];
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
                ws.aaLogX[idx] = nextLog;
                nextLen[idx] = (nextLog == prevLog) ? curLen[idx] : core::approx::exp(nextLog);
                const double d = nextLog - prevLog;
                sumSq += d * d;
            }
            ws.deltaSqBlocks[std::size_t(block)] = sumSq;
        });
    } else {
        if (spike) aa.reset();
        forLidBlocksTeamCyclic(n, tid, teamSize, [&](int block, int first, int last) {
            double sumSq = 0.0;
            for (int i = first; i < last; ++i) {
                const std::size_t idx = std::size_t(i);
                if (!ws.aaActive[idx] || !(curLen[idx] > 0.0) || !(nextLen[idx] > 0.0)) continue;
                const double prevLog = ws.aaPrevX[idx];
                const double fVal = ws.aaPrevF[idx];
                if (fVal == 0.0) {
                    nextLen[idx] = curLen[idx];
                } else {
                    double step = beta * fVal;
                    if (lastSlot >= 0) {
                        const double dx = ws.aaX[idx][std::size_t(lastSlot)];
                        const double df = ws.aaF[idx][std::size_t(lastSlot)];
                        const double prevF = fVal - df;
                        if (fVal * prevF < 0.0 && dx * prevF > 0.0 && std::abs(df) > 1.0e-18) {
                            const double frac = std::clamp(std::abs(fVal) / (std::abs(fVal) + std::abs(prevF)), 0.15, 0.85);
                            step = -dx * frac;
                        } else if (fVal * prevF > 0.0 && std::abs(fVal) >= 0.95 * std::abs(prevF)) {
                            step = std::clamp(1.5 * fVal, -stepBound, stepBound);
                        }
                    }
                    const double nextLog = prevLog + std::clamp(step, -stepBound, stepBound);
                    ws.aaLogX[idx] = nextLog;
                    nextLen[idx] = core::approx::exp(nextLog);
                    const double d = nextLog - prevLog;
                    sumSq += d * d;
                }
            }
            ws.deltaSqBlocks[std::size_t(block)] = sumSq;
        });
    }
    barrier.sync(teamSize);
    double totalSq = 0.0;
    for (int b = 0; b < blocks; ++b) totalSq += ws.deltaSqBlocks[std::size_t(b)];
    return std::sqrt(totalSq / double(std::max(1, n)));
}

} // namespace derivean::rheology
