// Persistent-team Anderson-accelerated Picard solver with Eisenstat-Walker adaptive PCG
// tolerance, lazy GMG reuse, and safeguarded best-state handoff to Newton-GMRES fallback.
#include "rheology/fn/LidMomentumInternal.hpp"
#include "rheology/fn/RheologyInternal.hpp"

#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace derivean::rheology {

// Returns true when ws.lidWs->tangentVelocity and triStrain match the final committed velocity.
bool runAndersonPicard(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                       const LidMomentumForcing& forcing, core::Workers* workers, RheologyWorkspace& ws) {
    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    const std::size_t nSize = std::size_t(n);
    auto& lidWs = *ws.lidWs;
    ws.lengthSquared.resize(nSize); ws.updated.resize(nSize);
    ws.bestRates.resize(nSize); ws.bestLengths.resize(nSize);
    ws.aaLogX.resize(nSize); ws.aaPrevX.resize(nSize); ws.aaPrevF.resize(nSize);
    ws.aaActive.assign(nSize, 0);
    constexpr int MaxPicardPasses = 224;
    ws.aaX.resize(nSize); ws.aaF.resize(nSize);
    const int blocks = lidBlockCount(n);
    ws.gramBlocks.resize(std::size_t(blocks));
    ws.deltaSqBlocks.resize(std::size_t(blocks));
    prepareLidMomentumTeamWorkspace(grid, geometry, lidWs, false);
    core::Workers* workPool = n >= 2048 ? workers : nullptr;

    const bool hasFabric = ctx.fabricAxis.size() == nSize && ctx.fabricAnisotropy.size() == nSize;
    if (hasFabric) ws.fabricYieldScale.assign(nSize, 1.0);
    else ws.fabricYieldScale.clear();
    const double* fabricPtr = hasFabric ? ws.fabricYieldScale.data() : nullptr;

    double bestError = std::numeric_limits<double>::infinity();
    bool stateMatchesBest = false;
    bool hasSavedBest = false;
    bool hitMaxPasses = false;
    bool finalSwapped = false;
    const char* sharedError = nullptr;
    alignas(64) std::atomic<int> dynBlock{0};

    auto runPicardTeam = [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
        profile::StepProfile* prof = (tid == 0) ? profile::activeProfile() : nullptr;
        AndersonState aa{};
        double localBestErr = std::numeric_limits<double>::infinity();
        double prevError = std::numeric_limits<double>::infinity();
        int baseCgIters = 0, prevCgIters = 0, passesSinceBest = 0;
        double rmsDeltaLogSinceMg = 0.0;
        bool localHasSaved = false;
        double* curLen = ws.lengthSquared.data();
        double* nextLen = ws.updated.data();
        bool swapped = false;

        auto saveBestTeam = [&](const double* srcLen) {
            forLidBlocksTeam(n, tid, teamSize, [&](int, int first, int last) {
                std::copy(lidWs.tangentVelocity.begin() + first, lidWs.tangentVelocity.begin() + last,
                          lidWs.bestTangentVelocity.begin() + first);
                std::copy(ws.rates.begin() + first, ws.rates.begin() + last, ws.bestRates.begin() + first);
                std::copy(srcLen + first, srcLen + last, ws.bestLengths.begin() + first);
            });
        };

        for (int pass = 0; pass <= MaxPicardPasses; ++pass) {
            if (prof) prof->picardPasses.fetch_add(1, std::memory_order_relaxed);
            // Freeze fabric orientation coupling after pass 24 once macroscopic principal stress
            // directions have settled, flushing stale pre-freeze Anderson history on pass 25.
            if ((hasFabric && pass == 25) || (passesSinceBest >= 40 && (pass % 48 == 0 || pass % 48 == 2)))
                aa.reset();

            if (pass > 0) {
                const bool canReuseAsm = lidWs.assembledGrid == &grid && &forcing == &lidWs.forcing;
                const double* __restrict asmLenPtr = canReuseAsm ? lidWs.assembledLenSq.data() : nullptr;
                const double* __restrict asmInvPtr = canReuseAsm ? lidWs.invLengthSquared.data() : nullptr;
                double* __restrict evalInvPtr = lidWs.evalInvLenSq.data();
                uint8_t* __restrict cellChangedPtr = canReuseAsm ? lidWs.cellChanged.data() : nullptr;
                forLidBlocksTeamDynamic(n, dynBlock, [&](int, int first, int last) {
                    if (hasFabric && pass <= 24)
                        updateFabricYieldScaleRange(ctx, geometry, ws, first, last);
                    computeLidLengthSquaredBatch(first, last, ws.cachedLid.data(), ws.rates.data(),
                                                 ws.strengthMeta.data(), ws.strengthLayers.data(),
                                                 nextLen, fabricPtr);
                    if (canReuseAsm) {
                        for (int i = first; i < last; ++i) {
                            const double lNew = nextLen[i];
                            if (lNew == asmLenPtr[i]) {
                                cellChangedPtr[i] = 0;
                                evalInvPtr[i] = asmInvPtr[i];
                            } else {
                                cellChangedPtr[i] = 1;
                                evalInvPtr[i] = lNew > 0.0 ? 1.0 / lNew : 0.0;
                            }
                        }
                    } else {
                        for (int i = first; i < last; ++i)
                            evalInvPtr[i] = nextLen[i] > 0.0 ? 1.0 / nextLen[i] : 0.0;
                    }
                });
                barrier.sync(teamSize);
                if (tid == 0) dynBlock.store(0, std::memory_order_relaxed);
                const double error = lidMomentumForceErrorDeltaTeam(
                    grid, nextLen, geometry, forcing, lidWs, tid, teamSize, barrier, true);
                if (error <= 1.0) {
                    std::swap(curLen, nextLen);
                    swapped = !swapped;
                    // Refresh invLengthSquared, triangle Reuss weights, and nodal strain/div
                    // to match the accepted `nextLen` candidate (zero stale Reuss ratios).
                    const size_t triCount = grid.triangles.size();
                    const double* __restrict invPtr = lidWs.evalInvLenSq.data();
                    forLidBlocksTeam(n, tid, teamSize, [&](int, int first, int last) {
                        std::copy(invPtr + first, invPtr + last, lidWs.invLengthSquared.begin() + first);
                    });
                    forLidBlocksTeam(int(triCount), tid, teamSize, [&](int, int first, int last) {
                        for (int i = first; i < last; ++i) {
                            if (!forcing.triActive[size_t(i)]) { lidWs.triangles[size_t(i)] = {}; continue; }
                            const auto [a, b, c] = geometry.triVerts[size_t(i)];
                            const double sLen = harmonicTriLengthFromInv(invPtr[a], invPtr[b], invPtr[c]) * forcing.triCompliance[size_t(i)];
                            lidWs.triangles[size_t(i)] = {geometry.triTwiceArea[size_t(i)] * sLen, sLen};
                        }
                    });
                    if (tid == 0) {
                        lidWs.assembledGrid = nullptr;
                        ctx.lastForceError = error;
                        ctx.lastSolveConverged = true;
                        stateMatchesBest = true;
                    }
                    barrier.sync(teamSize);
                    recoverLidMomentumStrainTeam(grid, geometry, lidWs.triangles, lidWs.tangentVelocity,
                                                 ws.rates, lidWs.triStrain, lidWs.squared,
                                                 lidWs.squaredNoShear, lidWs.invLengthSquared, false,
                                                 tid, teamSize, barrier);
                    break;
                }
                const bool improved = (pass >= 20) && (error < localBestErr);
                if (improved) {
                    localBestErr = error;
                    passesSinceBest = 0;
                    saveBestTeam(nextLen);
                    localHasSaved = true;
                } else if (localHasSaved) {
                    ++passesSinceBest;
                }
                // Bail out of Picard limit cycles once past Anderson/tolScale tightening with no improvement.
                if (pass == MaxPicardPasses || (pass >= 144 && passesSinceBest >= 48 && localBestErr > 2.5)) {
                    if (!localHasSaved) {
                        localBestErr = error;
                        saveBestTeam(nextLen);
                        localHasSaved = true;
                    }
                    if (tid == 0) {
                        bestError = localBestErr;
                        hasSavedBest = localHasSaved;
                        hitMaxPasses = true;
                    }
                    break;
                }

                rmsDeltaLogSinceMg += applyAndersonStepTeam(
                    n, blocks, pass, error, prevError, passesSinceBest, lidCellErrorSquared(lidWs),
                    aa, curLen, nextLen, ws, tid, teamSize, barrier);
                prevError = error;
            } else {
                forLidBlocksTeamDynamic(n, dynBlock, [&](int, int first, int last) {
                    computeLidLengthSquaredBatch(first, last, ws.cachedLid.data(), ws.rates.data(),
                                                 ws.strengthMeta.data(), ws.strengthLayers.data(),
                                                 nextLen, fabricPtr);
                    for (int i = first; i < last; ++i)
                        ws.aaLogX[std::size_t(i)] = nextLen[i] > 0.0 ? core::approx::log(nextLen[i]) : 0.0;
                });
                barrier.sync(teamSize);
                if (tid == 0) dynBlock.store(0, std::memory_order_relaxed);
            }

            std::swap(curLen, nextLen);
            swapped = !swapped;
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

            assembleLidMomentumTeam(grid, curLen, ctx.lid.velocity, geometry, forcing, lidWs,
                                    pass > 0, tid, teamSize, barrier);
            const double scale = std::max(1.0e-6, tolScale);
            const int cgIters = solveLidMomentumPcgTeam(
                geometry, lidWs, forcing.rhs, forcing.invArea,
                forcing.toleranceSquared * scale * scale, scale, rebuildMg,
                tid, teamSize, barrier, sharedError);
            if (cgIters < 0) break;
            {
                profile::ScopedTimer strainTimer(prof ? &prof->lidStrainUs : nullptr);
                recoverLidMomentumStrainTeam(grid, geometry, lidWs.triangles, lidWs.tangentVelocity,
                                             ws.rates, lidWs.triStrain, lidWs.squared,
                                             lidWs.squaredNoShear, lidWs.invLengthSquared, false,
                                             tid, teamSize, barrier);
            }
            if (pass == 0) baseCgIters = std::max(4, cgIters);
            else if (tolScale <= 1.5 && baseCgIters <= 4) baseCgIters = std::max(4, cgIters);
            prevCgIters = cgIters;
        }
        if (tid == 0) finalSwapped = swapped;
    };

    if (workPool) {
        const int maxP = std::min(8, int(workPool->threads()) + 1);
        workPool->runTeam(maxP, runPicardTeam);
    } else {
        core::Workers::TeamBarrier local;
        runPicardTeam(0, 1, local);
    }
    if (finalSwapped) ws.lengthSquared.swap(ws.updated);
    if (sharedError) throw std::runtime_error(sharedError);

    if (hitMaxPasses) {
        if (runNewtonGmresFallback(ctx, geometry, forcing, workers, workPool, ws, bestError, hasSavedBest)) {
            stateMatchesBest = true;
        } else {
            restoreLidBestTangentVelocity(lidWs);
            ws.rates.swap(ws.bestRates);
            ws.lengthSquared.swap(ws.bestLengths);
            stateMatchesBest = false;
            ctx.lastForceError = bestError;
            ctx.lastSolveConverged = std::isfinite(bestError) && bestError <= 1.0;
        }
    }

    recoverLidShearRates(grid, geometry, forcing, lidWs, ws.lengthSquared, ws.rates, stateMatchesBest, workers);
    if (hasFabric) updateFabricYieldScale(ctx, geometry, workers, ws);
    projectLidVelocity(grid, geometry, lidWs, ctx.lid.velocity, workers);
    return stateMatchesBest;
}

} // namespace derivean::rheology
