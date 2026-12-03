// Mixed-precision GMG-PCG solver with lazy V-cycle reuse, Eisenstat-Walker adaptive tolerance,
// and persistent-team synchronization (Hestenes & Stiefel 1952; Brandt 1977).
#include "rheology/fn/LidMomentumInternal.hpp"
#include "rheology/fn/LidPcgKernels.hpp"

#include "core/service/Workers.hpp"
#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace derivean::rheology {

int solveLidMomentumPcg(const LidMomentumGeometry& geometry, LidMomentumWorkspace& ws,
                        std::span<const TangentVector> rhs, std::span<const double> invArea,
                        double toleranceSquared, double tolScale, bool rebuildMg, core::Workers* workers) {
    const grid::IcoGrid& grid = *geometry.grid;
    const int n = grid.cells;
    const size_t blocks = size_t(lidBlockCount(n));
    ws.partialScalar.resize(blocks);
    ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n));
    ws.direction.resize(size_t(n));
    ws.preconditioned.resize(size_t(n));

    auto& velocity = ws.tangentVelocity;
    auto& applied = ws.applied;
    auto& residual = ws.residual;
    auto& direction = ws.direction;
    auto& preconditioned = ws.preconditioned;
    auto& partial = ws.partialScalar;

    core::Workers* cgWorkers = n >= LidParallelCells ? workers : nullptr;

    profile::StepProfile* prof = profile::activeProfile();
    profile::ScopedTimer solveTimer(prof ? &prof->lidSolveUs : nullptr);
    if (prof) prof->lidSolves.fetch_add(1, std::memory_order_relaxed);

    const LidRow* __restrict rowPtr = ws.rows.data();
    const auto* __restrict nbrPtr = geometry.multigrid.levelNbr.back().data();
    const TangentVector* __restrict rhsPtr = rhs.data();
    const double* __restrict invAreaPtr = invArea.data();
    TangentVector* __restrict velPtr = velocity.data();
    TangentVector* __restrict appPtr = applied.data();
    TangentVector* __restrict resPtr = residual.data();
    TangentVector* __restrict dirPtr = direction.data();
    TangentVector* __restrict prePtr = preconditioned.data();
    const ColBlock2x2F32* __restrict invDiagF32Ptr = ws.invDiagF32.data();

    const auto reduceSum = [&] {
        double sum = 0.0;
        for (double v : partial) sum += v;
        return sum;
    };
    const auto reduceMax = [&] {
        double peak = 0.0;
        for (double v : partial) peak = std::max(peak, v);
        return peak;
    };

    if (rebuildMg) ws.mgReady = false;
    bool mgBuiltThisSolve = ws.mgReady && ws.mgGrid == &grid;
    ws.residualExact = true;

    bool initialResDone = false;
    if (!mgBuiltThisSolve) {
        // Check initial residual before paying Galerkin coarsening when already converged.
        forLidBlocks(n, cgWorkers, [&](int block, int first, int last) {
            partial[size_t(block)] = lidApplyResidualRange(
                first, last, rowPtr, nbrPtr, rhsPtr, velPtr, invAreaPtr, resPtr,
                false, nullptr, nullptr, nullptr, 0.0f);
        });
        if (reduceMax() <= toleranceSquared) return 0;
        if (prof) prof->mgRebuilds.fetch_add(1, std::memory_order_relaxed);
        setupLidMultigrid(geometry.multigrid, ws.rows, ws.edgeBlocks, ws.mg, workers);
        ws.mgReady = true;
        ws.mgGrid = &grid;
        mgBuiltThisSolve = true;
        initialResDone = true;
    }

    const bool hasMgFineLevel = geometry.multigrid.topLevel() >= 1;
    const bool loopFuse = hasMgFineLevel
        && ws.mg.levels.size() == size_t(geometry.multigrid.topLevel()) + 1
        && ws.mg.levels.back().b.size() >= size_t(n)
        && ws.mg.levels.back().u.size() >= size_t(n)
        && ws.mg.levels.back().tmp.size() >= size_t(n);
    const bool fineSingleSmooth = lidUseSingleFineSmooth(n);
    const float fineStep1Omega = fineSingleSmooth ? LidSingleStepOmega : LidChebOmega1;
    TangentVectorF32* __restrict mgBPtr = loopFuse ? ws.mg.levels.back().b.data() : nullptr;
    TangentVectorF32* __restrict mgStep1Ptr = loopFuse
        ? (fineSingleSmooth ? ws.mg.levels.back().u.data() : ws.mg.levels.back().tmp.data())
        : nullptr;

    // Shared scalars broadcast by tid=0 between team barriers.
    double sharedMaxSq = 0.0;
    double sharedWork = 0.0;
    double sharedPreDot = 0.0;
    double sharedRz = 0.0;
    double sharedStep = 0.0;
    double sharedBeta = 0.0;
    int sharedIters = 0;
    int sharedAction = 0; // 0 = continue, 1 = done, 2 = restart-continue, 3 = error
    const char* sharedError = nullptr;

    auto runSolverBody = [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
        auto applyTeam = [&](const TangentVector* __restrict uPtr) {
            forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                partial[size_t(block)] = lidApplyRowRange(first, last, rowPtr, nbrPtr, uPtr, appPtr);
            });
            barrier.sync(teamSize);
            if (tid == 0) sharedWork = reduceSum();
            barrier.sync(teamSize);
        };

        auto applyAndResidualTeam = [&](bool fuseStep1) {
            forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                partial[size_t(block)] = lidApplyResidualRange(
                    first, last, rowPtr, nbrPtr, rhsPtr, velPtr, invAreaPtr, resPtr,
                    fuseStep1, invDiagF32Ptr, mgBPtr, mgStep1Ptr, fineStep1Omega);
            });
            barrier.sync(teamSize);
            if (tid == 0) sharedMaxSq = reduceMax();
            barrier.sync(teamSize);
        };

        auto preconditionTeam = [&](std::span<const TangentVector> r, std::span<TangentVector> z, bool preStep1Ready) {
            applyLidMultigridVcycleTeam(geometry.multigrid, ws.rows4F32, ws.invDiagF32, ws.mg,
                                        r, z, tid, teamSize, barrier, sharedPreDot, preStep1Ready);
            if (!(sharedPreDot > 0.0) || !std::isfinite(sharedPreDot)) {
                const TangentVector* __restrict rIn = r.data();
                TangentVector* __restrict zOut = z.data();
                forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                    partial[size_t(block)] = lidDiagPrecondRange(first, last, rowPtr, rIn, zOut);
                });
                barrier.sync(teamSize);
                if (tid == 0) sharedPreDot = reduceSum();
                barrier.sync(teamSize);
            }
        };

        if (!initialResDone) {
            applyAndResidualTeam(loopFuse);
            if (sharedMaxSq <= toleranceSquared) return;
        }
        preconditionTeam(residual, direction, !initialResDone && loopFuse);
        if (tid == 0) {
            sharedRz = sharedPreDot;
            if (!std::isfinite(sharedRz) || !(sharedRz > 0.0)) {
                sharedError = "lid membrane preconditioner returned non-positive or non-finite dot product";
                sharedAction = 3;
            }
        }
        barrier.sync(teamSize);
        if (sharedAction == 3) return;

        constexpr int MaxIterations = 4096;
        for (int iteration = 0; iteration < MaxIterations; ++iteration) {
            if (tid == 0) {
                ++sharedIters;
                if (prof) prof->lidCgIters.fetch_add(1, std::memory_order_relaxed);
            }
            applyTeam(dirPtr);
            if (tid == 0) {
                sharedStep = sharedRz / sharedWork;
                const bool bad = !(sharedStep > 0.0) || !std::isfinite(sharedStep)
                              || !(sharedWork > 0.0) || !std::isfinite(sharedWork);
                sharedAction = bad ? 3 : 0;
            }
            barrier.sync(teamSize);
            if (sharedAction == 3) {
                applyAndResidualTeam(loopFuse);
                if (sharedMaxSq <= toleranceSquared) return;
                if (tid == 0) sharedError = "lid membrane lost positive conjugate-gradient descent";
                return;
            }

            const double step = sharedStep;
            forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                partial[size_t(block)] = lidStepVelocityResidualRange(
                    first, last, step, velPtr, dirPtr, resPtr, appPtr, invAreaPtr,
                    loopFuse, invDiagF32Ptr, mgBPtr, mgStep1Ptr, fineStep1Omega);
            });
            barrier.sync(teamSize);
            if (tid == 0) {
                sharedMaxSq = reduceMax();
                if (sharedMaxSq <= toleranceSquared) {
                    if (tolScale > 1.0 && sharedIters < 8) {
                        ws.residualExact = false;
                        sharedAction = 1;
                    } else {
                        sharedAction = 2;
                    }
                } else {
                    sharedAction = 0;
                }
            }
            barrier.sync(teamSize);
            if (sharedAction == 1) return;
            if (sharedAction == 2) {
                applyAndResidualTeam(loopFuse);
                if (tid == 0) ws.residualExact = true;
                if (sharedMaxSq <= toleranceSquared) return;
                preconditionTeam(residual, direction, loopFuse);
                if (tid == 0) {
                    sharedRz = sharedPreDot;
                    sharedAction = 0;
                }
                barrier.sync(teamSize);
                continue;
            }

            preconditionTeam(residual, preconditioned, loopFuse);
            if (tid == 0) {
                sharedBeta = sharedPreDot / sharedRz;
                sharedRz = sharedPreDot;
            }
            barrier.sync(teamSize);
            const double beta = sharedBeta;
            forLidBlocksTeam(n, tid, teamSize, [&](int, int first, int last) {
                for (int i = first; i < last; ++i)
                    dirPtr[i] = prePtr[i] + dirPtr[i] * beta;
            });
            barrier.sync(teamSize);
        }

        applyAndResidualTeam(false);
        if (tid == 0 && sharedMaxSq > toleranceSquared)
            sharedError = "lid membrane did not converge to the force tolerance";
    };

    if (cgWorkers) {
        // Cap spin-barrier persistent team at 8 threads: balances authoritative L5's 20 blocks
        // while leaving OS/compositor headroom on desktop P-cores to avoid barrier preemption convoys.
        const int maxP = std::min(8, int(cgWorkers->threads()) + 1);
        cgWorkers->runTeam(maxP, runSolverBody);
    } else {
        core::Workers::TeamBarrier local;
        runSolverBody(0, 1, local);
    }
    if (sharedError) throw std::runtime_error(sharedError);
    return sharedIters;
}

} // namespace derivean::rheology
