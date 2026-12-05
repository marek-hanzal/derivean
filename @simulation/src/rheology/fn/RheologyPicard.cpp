#include "rheology/fn/RheologyInternal.hpp"

#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::rheology {

// Returns true when ws.lidWs->tangentVelocity and triStrain match the final committed velocity.
bool runAndersonPicard(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                       const LidMomentumForcing& forcing, core::Workers* workers, RheologyWorkspace& ws) {
    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    const std::size_t nSize = std::size_t(n);
    auto& lidWs = *ws.lidWs;
    ws.lengthSquared.resize(nSize);
    ws.updated.resize(nSize);
    ws.aaLogX.resize(nSize);
    ws.aaPrevX.resize(nSize);
    ws.aaPrevF.resize(nSize);
    ws.aaActive.assign(nSize, 0);
    constexpr int MaxPicardPasses = 384;
    constexpr int AndersonM = RheologyWorkspace::MaxAnderson;
    ws.aaX.resize(nSize);
    ws.aaF.resize(nSize);
    const int blocks = lidBlockCount(n);
    ws.gramBlocks.resize(std::size_t(blocks));
    ws.deltaSqBlocks.resize(std::size_t(blocks));
    core::Workers* workPool = n >= 2048 ? workers : nullptr;

    int aaCount = 0;
    std::array<int, AndersonM> aaOrder{};
    std::iota(aaOrder.begin(), aaOrder.end(), 0);
    double bestError = std::numeric_limits<double>::infinity();
    double prevError = std::numeric_limits<double>::infinity();
    int baseCgIters = 0, prevCgIters = 0, passesSinceBest = 0;
    double rmsDeltaLogSinceMg = 0.0;
    bool stateMatchesBest = false;
    bool hasSavedBest = false;

    const bool hasFabric = ctx.fabricAxis.size() == nSize && ctx.fabricAnisotropy.size() == nSize;
    if (hasFabric) ws.fabricYieldScale.assign(nSize, 1.0);
    else ws.fabricYieldScale.clear();

    profile::StepProfile* prof = profile::activeProfile();
    for (int pass = 0; pass <= MaxPicardPasses; ++pass) {
        if (prof) prof->picardPasses.fetch_add(1, std::memory_order_relaxed);
        // Freeze fabric orientation coupling after pass 24 once macroscopic principal stress
        // directions have settled, flushing stale pre-freeze Anderson history on pass 25.
        if (hasFabric && pass > 0 && pass <= 24) updateFabricYieldScale(ctx, geometry, workers, ws);
        if ((hasFabric && pass == 25) || (passesSinceBest >= 40 && (pass % 48 == 0 || pass % 48 == 2))) aaCount = 0;
        const double* fabricPtr = ws.fabricYieldScale.size() == nSize ? ws.fabricYieldScale.data() : nullptr;
        forRheologyCells(n, workers, [&](int begin, int end) {
            computeLidLengthSquaredBatch(begin, end, ws.cachedLid.data(), ws.rates.data(),
                                         ws.strengthMeta.data(), ws.strengthLayers.data(),
                                         ws.updated.data(), fabricPtr);
        });

        if (pass > 0) {
            const double error = lidMomentumForceErrorPrepared(grid, ws.updated, ctx.lid.velocity, workers,
                                                               geometry, forcing, lidWs, true);
            if (error <= 1.0) {
                ws.lengthSquared.swap(ws.updated);
                ctx.lastForceError = error;
                ctx.lastSolveConverged = true;
                stateMatchesBest = true;
                break;
            }
            const bool improved = (pass >= 20) && (error < bestError);
            if (improved) {
                bestError = error;
                passesSinceBest = 0;
                if (pass < MaxPicardPasses) {
                    saveLidBestPicardState(lidWs, ws.rates, ws.bestRates, ws.updated, ws.bestLengths, workPool);
                    hasSavedBest = true;
                }
            } else if (hasSavedBest) {
                ++passesSinceBest;
            }
            if (pass == MaxPicardPasses) {
                if (runNewtonGmresFallback(ctx, geometry, forcing, workers, workPool, ws, bestError, hasSavedBest)) {
                    stateMatchesBest = true;
                    break;
                }
                if (improved || !hasSavedBest) {
                    ws.lengthSquared.swap(ws.updated);
                    stateMatchesBest = true;
                    bestError = error;
                } else if (std::isfinite(bestError)) {
                    restoreLidBestTangentVelocity(lidWs);
                    ws.rates.swap(ws.bestRates);
                    ws.lengthSquared.swap(ws.bestLengths);
                    stateMatchesBest = false;
                }
                ctx.lastForceError = bestError;
                ctx.lastSolveConverged = std::isfinite(bestError) && bestError <= 1.0;
                break;
            }

            rmsDeltaLogSinceMg += applyAndersonStep(n, blocks, pass, error, prevError,
                                                    passesSinceBest, lidCellErrorSquared(lidWs),
                                                    aaCount, aaOrder, workers, workPool, ws);
            prevError = error;
        } else {
            forRheologyCells(n, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i)
                    ws.aaLogX[std::size_t(i)] = ws.updated[std::size_t(i)] > 0.0 ? core::approx::log(ws.updated[std::size_t(i)]) : 0.0;
            });
        }

        ws.lengthSquared.swap(ws.updated);
        // Eisenstat-Walker adaptive linear tolerance (including loose pass 0) & lazy SPD GMG reuse.
        // Pass 0 always rebuilds GMG deterministically so seekPlanet is bit-identical to evolve.
        const double tolScale = (pass == 0) ? 12.0
            : (pass >= 96) ? 0.10
            : (pass >= 48) ? 0.15
            : (pass < MaxPicardPasses - 1 && prevError > 2.0) ? std::clamp(0.30 * prevError, 1.0, 16.0)
            : (pass >= 16 ? 0.25 : 1.0);
        const bool rebuildMg = (pass == 0) || (rmsDeltaLogSinceMg > 0.5)
                            || (baseCgIters > 0 && prevCgIters > std::max(10, baseCgIters * 2))
                            || (pass == MaxPicardPasses - 1);
        if (rebuildMg) rmsDeltaLogSinceMg = 0.0;
        int cgIters = 0;
        solveLidMomentumPrepared(grid, ws.lengthSquared, ctx.lid.velocity, workers, ws.rates,
                                 geometry, forcing, lidWs,
                                 {tolScale, rebuildMg, pass > 0, false, &cgIters, false});
        if (pass == 0) baseCgIters = std::max(4, cgIters);
        else if (tolScale <= 1.5 && baseCgIters <= 4) baseCgIters = std::max(4, cgIters);
        prevCgIters = cgIters;
    }

    recoverLidShearRates(grid, geometry, forcing, lidWs, ws.lengthSquared, ws.rates, stateMatchesBest, workers);
    if (hasFabric) updateFabricYieldScale(ctx, geometry, workers, ws);
    projectLidVelocity(grid, geometry, lidWs, ctx.lid.velocity, workers);
    return stateMatchesBest;
}

} // namespace derivean::rheology
