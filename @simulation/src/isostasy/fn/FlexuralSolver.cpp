#include "isostasy/fn/FlexuralSolver.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "isostasy/fn/FlexuralKernels.hpp"
#include "isostasy/fn/FlexuralMultigrid.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::isostasy {

FlexWorkspace& flexWorkspace() {
    static thread_local FlexWorkspace tlsWs;
    return tlsWs;
}

FlexureSolveStatus solveFlexuralPlate(const grid::IcoGrid& grid, FlexWorkspace& ws,
                                      std::vector<double>& solution,
                                      std::span<const double> rhsIn,
                                      std::span<const double> kNorm,
                                      std::span<const double> rigidityNorm,
                                      std::span<const uint8_t> brokenEdge,
                                      bool anyBroken,
                                      core::Workers* workers) {
    FlexureSolveStatus status{true, 0, 0.0};
    const int n = grid.cells;
    if (rigidityNorm.size() != size_t(n) || kNorm.size() != size_t(n)
        || rhsIn.size() != size_t(n) || solution.size() != size_t(n)) {
        status = {false, 0, std::numeric_limits<double>::infinity()};
        ws.lastStatus = status; return status;
    }
    detail::ensureFlexGridCache(grid, ws);
    bool anyFlex = false;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(rigidityNorm[size_t(i)])) {
            status = {false, 0, std::numeric_limits<double>::infinity()}; ws.lastStatus = status; return status;
        }
        anyFlex |= rigidityNorm[size_t(i)] > 0.0;
    }
    if (!anyFlex) {
        bool finiteOk = true;
        for (int i = 0; i < n; ++i) {
            const double v = rhsIn[size_t(i)] / kNorm[size_t(i)];
            solution[size_t(i)] = v; finiteOk &= std::isfinite(v);
        }
        status = {finiteOk, 0, finiteOk ? 0.0 : std::numeric_limits<double>::infinity()};
        ws.lastStatus = status; return status;
    }

    const bool useBroken = anyBroken && brokenEdge.size() == grid.edges.size();
    const int blocks = rheology::lidBlockCount(n);
    ws.invDiag.resize(size_t(n)); ws.scratch.resize(size_t(n)); ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n)); ws.precond.resize(size_t(n)); ws.direction.resize(size_t(n));
    ws.partialA.resize(size_t(blocks)); ws.partialB.resize(size_t(blocks)); ws.partial4.resize(size_t(blocks));
    if (useBroken) ws.effRigidity.resize(size_t(n));

    auto mg = ensureFlexMultigrid(grid, ws.mg);
    const auto& activeWeights = useBroken ? ws.weights : ws.baseWeights;
    const double* __restrict invA = ws.invArea.data();
    const double* __restrict rig = useBroken ? ws.effRigidity.data() : rigidityNorm.data();
    const double* __restrict kPtr = kNorm.data();
    const double* __restrict rhsPtr = rhsIn.data();
    const double* __restrict area = grid.area.data();
    const auto* __restrict nbrPtr = ws.nbrs.data();
    const auto* __restrict wPtr = activeWeights.data();
    double* __restrict solPtr = solution.data();
    double* __restrict scPtr = ws.scratch.data();
    double* __restrict appPtr = ws.applied.data();
    double* __restrict resPtr = ws.residual.data();
    double* __restrict prePtr = ws.precond.data();
    double* __restrict dirPtr = ws.direction.data();
    double* __restrict invDPtr = ws.invDiag.data();
    double* __restrict partA = ws.partialA.data();
    double* __restrict partB = ws.partialB.data();
    profile::StepProfile* prof = profile::activeProfile();
    constexpr double RelTol = 1.0e-7;
    constexpr int MaxIterations = 256;

    auto runSolverBody = [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
        if (useBroken) {
            rheology::forLidBlocksTeam(n, tid, teamSize, [&](int, int b, int e) {
                for (int i = b; i < e; ++i) {
                    auto& w = ws.weights[size_t(i)];
                    w = ws.baseWeights[size_t(i)];
                    bool eb = false;
                    for (int k = 0; k < grid.degree[size_t(i)]; ++k)
                        if (brokenEdge[size_t(grid.cellEdges[size_t(i)][k])]) { w[k] = 0.0; eb = true; }
                    ws.effRigidity[size_t(i)] = eb ? 0.0 : rigidityNorm[size_t(i)];
                }
            });
            barrier.sync(teamSize);
        }

        rheology::forLidBlocksTeam(n, tid, teamSize, [&](int bi, int first, int last) {
            detail::flexEvalDiagBlock(grid, wPtr, invA, rig, kPtr, rhsPtr, area, solPtr, invDPtr,
                                      ws.partial4[size_t(bi)], first, last);
        });
        barrier.sync(teamSize);
        double rhsInt = 0.0, solInt = 0.0, kInt = 0.0, rhsL2 = 0.0;
        for (int b = 0; b < blocks; ++b) {
            rhsInt += ws.partial4[size_t(b)][0]; solInt += ws.partial4[size_t(b)][1];
            kInt += ws.partial4[size_t(b)][2]; rhsL2 += ws.partial4[size_t(b)][3];
        }
        if (!std::isfinite(rhsL2) || !std::isfinite(kInt) || !std::isfinite(solInt)) {
            if (tid == 0) status = {false, 0, std::numeric_limits<double>::infinity()};
            return;
        }
        if (!(rhsL2 > 1.0e-30)) {
            rheology::forLidBlocksTeam(n, tid, teamSize, [&](int, int b, int e) {
                for (int i = b; i < e; ++i) solPtr[i] = 0.0;
            });
            barrier.sync(teamSize);
            if (tid == 0) status = {true, 0, 0.0};
            return;
        }
        if (kInt > 0.0) {
            const double meanShift = (rhsInt - solInt) / kInt;
            if (std::isfinite(meanShift) && std::abs(meanShift) > 0.0) {
                rheology::forLidBlocksTeam(n, tid, teamSize, [&](int, int b, int e) {
                    for (int i = b; i < e; ++i) solPtr[i] += meanShift;
                });
                barrier.sync(teamSize);
            }
        }

        auto applyPrecondTeam = [&](bool preSmooth0Done) {
            if (mg) {
                applyFlexVcycleTeam(*mg, resPtr, prePtr, area, partA, preSmooth0Done, tid, teamSize, barrier);
            } else {
                rheology::forLidBlocksTeam(n, tid, teamSize, [&](int bi, int b, int e) {
                    double acc = 0.0;
                    for (int i = b; i < e; ++i) {
                        const double zi = resPtr[i] * invDPtr[i];
                        prePtr[i] = zi;
                        acc += area[i] * resPtr[i] * zi;
                    }
                    partA[bi] = acc;
                });
                barrier.sync(teamSize);
            }
            return detail::flexReduceAscending(partA, blocks);
        };

        rheology::forLidBlocksTeam(n, tid, teamSize, [&](int, int b, int e) {
            detail::flexPass1Range(nbrPtr, wPtr, invA, rig, solPtr, scPtr, b, e);
        });
        barrier.sync(teamSize);
        rheology::forLidBlocksTeam(n, tid, teamSize, [&](int bi, int b, int e) {
            detail::flexPass2DotRange(nbrPtr, wPtr, invA, kPtr, solPtr, scPtr, appPtr, area, false, b, e);
            double acc = 0.0;
            for (int i = b; i < e; ++i) {
                const double r = rhsPtr[i] - appPtr[i];
                resPtr[i] = r;
                if (mg) prePtr[i] = FlexSmootherOmega * invDPtr[i] * r;
                acc += area[i] * r * r;
            }
            partB[bi] = acc;
        });
        barrier.sync(teamSize);
        double resL2 = detail::flexReduceAscending(partB, blocks);
        double relRes = std::sqrt(resL2 / rhsL2);
        int iter = 0;

        if (relRes > RelTol) {
            if (mg) {
                if (tid == 0)
                    prepareFlexMultigridOperators(*mg, kNorm, std::span<const double>(rig, size_t(n)),
                                                  ws.invDiag, activeWeights, brokenEdge, useBroken, nullptr);
                barrier.sync(teamSize);
            }
            double rz = applyPrecondTeam(true);
            rheology::forLidBlocksTeam(n, tid, teamSize, [&](int, int b, int e) {
                for (int i = b; i < e; ++i) dirPtr[i] = prePtr[i];
            });
            barrier.sync(teamSize);

            for (; iter < MaxIterations && relRes > RelTol && rz > 0.0 && std::isfinite(rz); ++iter) {
                if (tid == 0 && prof) prof->flexCgIters.fetch_add(1, std::memory_order_relaxed);
                rheology::forLidBlocksTeam(n, tid, teamSize, [&](int, int b, int e) {
                    detail::flexPass1Range(nbrPtr, wPtr, invA, rig, dirPtr, scPtr, b, e);
                });
                barrier.sync(teamSize);
                rheology::forLidBlocksTeam(n, tid, teamSize, [&](int bi, int b, int e) {
                    partA[bi] = detail::flexPass2DotRange(nbrPtr, wPtr, invA, kPtr, dirPtr, scPtr, appPtr, area, true, b, e);
                });
                barrier.sync(teamSize);
                const double denom = detail::flexReduceAscending(partA, blocks);
                if (!(denom > 0.0) || !std::isfinite(denom)) break;
                const double alpha = rz / denom;
                if (!std::isfinite(alpha)) break;

                rheology::forLidBlocksTeam(n, tid, teamSize, [&](int bi, int b, int e) {
                    double acc = 0.0;
                    for (int i = b; i < e; ++i) {
                        solPtr[i] += alpha * dirPtr[i];
                        const double r = resPtr[i] - alpha * appPtr[i];
                        resPtr[i] = r;
                        if (mg) prePtr[i] = FlexSmootherOmega * invDPtr[i] * r;
                        acc += area[i] * r * r;
                    }
                    partB[bi] = acc;
                });
                barrier.sync(teamSize);
                resL2 = detail::flexReduceAscending(partB, blocks);
                relRes = std::sqrt(resL2 / rhsL2);
                if (relRes <= RelTol) { ++iter; break; }

                const double rzNext = applyPrecondTeam(true);
                if (!std::isfinite(rzNext) || !(rzNext > 0.0)) { ++iter; break; }
                const double beta = rzNext / rz;
                rheology::forLidBlocksTeam(n, tid, teamSize, [&](int, int b, int e) {
                    for (int i = b; i < e; ++i) dirPtr[i] = prePtr[i] + beta * dirPtr[i];
                });
                barrier.sync(teamSize);
                rz = rzNext;
            }
        }
        if (tid == 0) {
            bool finiteSol = std::isfinite(relRes);
            for (int i = 0; finiteSol && i < n; ++i) finiteSol &= std::isfinite(solPtr[i]);
            status = {finiteSol && relRes <= 1.0e-6, iter, finiteSol ? relRes : std::numeric_limits<double>::infinity()};
        }
    };

    if (workers && n >= 2048) {
        const int maxP = std::min(8, int(workers->threads()) + 1);
        workers->runTeam(maxP, runSolverBody);
    } else {
        core::Workers::TeamBarrier local;
        runSolverBody(0, 1, local);
    }
    ws.lastStatus = status;
    return status;
}

} // namespace derivean::isostasy
