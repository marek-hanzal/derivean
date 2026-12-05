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

int solveLidMomentumPcgTeam(const LidMomentumGeometry& geometry, LidMomentumWorkspace& ws,
                            std::span<const TangentVector> rhs, std::span<const double> invArea,
                            double toleranceSquared, double tolScale, bool rebuildMg,
                            int tid, int teamSize, core::Workers::TeamBarrier& barrier,
                            const char*& outError) {
    const grid::IcoGrid& grid = *geometry.grid;
    const int n = grid.cells;
    const int blocks = lidBlockCount(n);

    profile::StepProfile* prof = (tid == 0) ? profile::activeProfile() : nullptr;
    profile::ScopedTimer solveTimer(prof ? &prof->lidSolveUs : nullptr);
    if (prof) prof->lidSolves.fetch_add(1, std::memory_order_relaxed);

    const LidRow* __restrict rowPtr = ws.rows.data();
    const auto* __restrict nbrPtr = geometry.multigrid.levelNbr.back().data();
    const TangentVector* __restrict rhsPtr = rhs.data();
    const double* __restrict invAreaPtr = invArea.data();
    TangentVector* __restrict velPtr = ws.tangentVelocity.data();
    TangentVector* __restrict appPtr = ws.applied.data();
    TangentVector* __restrict resPtr = ws.residual.data();
    TangentVector* __restrict dirPtr = ws.direction.data();
    TangentVector* __restrict prePtr = ws.preconditioned.data();
    const ColBlock2x2F32* __restrict invDiagF32Ptr = ws.invDiagF32.data();
    // Double-buffered block partials separated by a 128-byte cache-line boundary allow every thread
    // to reduce in ascending block order locally after the compute barrier without a broadcast barrier
    // or false sharing between consecutive reduction buffers.
    const size_t partialStride = (size_t(blocks) + 15u) & ~size_t(15u);
    double* __restrict pA = ws.partialScalar.data();
    double* __restrict pB = pA + partialStride;

    const auto reduceSum = [blocks](const double* p) {
        double sum = 0.0;
        for (int b = 0; b < blocks; ++b) sum += p[b];
        return sum;
    };
    const auto reduceMax = [blocks](const double* p) {
        double peak = 0.0;
        for (int b = 0; b < blocks; ++b) peak = std::max(peak, p[b]);
        return peak;
    };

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

    auto applyTeam = [&](const TangentVector* __restrict uPtr) -> double {
        forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
            pA[block] = lidApplyRowRange(first, last, rowPtr, nbrPtr, uPtr, appPtr);
        });
        barrier.sync(teamSize);
        return reduceSum(pA);
    };

    auto applyAndResidualTeam = [&](bool fuseStep1, double* __restrict pOut) -> double {
        forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
            pOut[block] = lidApplyResidualRange(
                first, last, rowPtr, nbrPtr, rhsPtr, velPtr, invAreaPtr, resPtr,
                fuseStep1, invDiagF32Ptr, mgBPtr, mgStep1Ptr, fineStep1Omega);
        });
        barrier.sync(teamSize);
        return reduceMax(pOut);
    };

    auto preconditionTeam = [&](std::span<const TangentVector> r, std::span<TangentVector> z,
                                bool preStep1Ready) -> double {
        double preDot = applyLidMultigridVcycleTeam(geometry.multigrid, ws.rows4F32, ws.invDiagF32, ws.mg,
                                                    r, z, tid, teamSize, barrier, preStep1Ready);
        if (!(preDot > 0.0) || !std::isfinite(preDot)) {
            const TangentVector* __restrict rIn = r.data();
            TangentVector* __restrict zOut = z.data();
            forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
                pB[block] = lidDiagPrecondRange(first, last, rowPtr, rIn, zOut);
            });
            barrier.sync(teamSize);
            preDot = reduceSum(pB);
        }
        return preDot;
    };

    const bool mgBuiltThisSolve = !rebuildMg && ws.mgReady && ws.mgGrid == &grid;
    if (tid == 0) ws.residualExact = true;

    bool initialResDone = false;
    if (!mgBuiltThisSolve) {
        // Check initial residual before paying Galerkin coarsening when already converged.
        const double initMaxSq = applyAndResidualTeam(false, pA);
        if (initMaxSq <= toleranceSquared) {
            if (tid == 0 && rebuildMg) ws.mgReady = false;
            return 0;
        }
        if (prof) prof->mgRebuilds.fetch_add(1, std::memory_order_relaxed);
        setupLidMultigridTeam(geometry.multigrid, ws.rows, ws.edgeBlocks, ws.mg, tid, teamSize, barrier);
        if (tid == 0) {
            ws.mgReady = true;
            ws.mgGrid = &grid;
        }
        initialResDone = true;
    }

    if (!initialResDone) {
        const double maxSq = applyAndResidualTeam(loopFuse, pB);
        if (maxSq <= toleranceSquared) return 0;
    }
    double rz = preconditionTeam(ws.residual, ws.direction, !initialResDone && loopFuse);
    if (!std::isfinite(rz) || !(rz > 0.0)) {
        if (tid == 0) outError = "lid membrane preconditioner returned non-positive or non-finite dot product";
        return -1;
    }

    constexpr int MaxIterations = 4096;
    int iters = 0;
    for (int iteration = 0; iteration < MaxIterations; ++iteration) {
        ++iters;
        if (prof) prof->lidCgIters.fetch_add(1, std::memory_order_relaxed);
        const double work = applyTeam(dirPtr);
        const double step = rz / work;
        if (!(step > 0.0) || !std::isfinite(step) || !(work > 0.0) || !std::isfinite(work)) {
            const double maxSq = applyAndResidualTeam(loopFuse, pB);
            if (maxSq <= toleranceSquared) return iters;
            if (tid == 0) outError = "lid membrane lost positive conjugate-gradient descent";
            return -1;
        }

        forLidBlocksTeam(n, tid, teamSize, [&](int block, int first, int last) {
            pB[block] = lidStepVelocityResidualRange(
                first, last, step, velPtr, dirPtr, resPtr, appPtr, invAreaPtr,
                loopFuse, invDiagF32Ptr, mgBPtr, mgStep1Ptr, fineStep1Omega);
        });
        barrier.sync(teamSize);
        const double maxSq = reduceMax(pB);
        if (maxSq <= toleranceSquared) {
            if (tolScale > 1.0 && iters < 8) {
                if (tid == 0) ws.residualExact = false;
                return iters;
            }
            const double exactMaxSq = applyAndResidualTeam(loopFuse, pA);
            if (tid == 0) ws.residualExact = true;
            if (exactMaxSq <= toleranceSquared) return iters;
            rz = preconditionTeam(ws.residual, ws.direction, loopFuse);
            continue;
        }

        const double preDot = preconditionTeam(ws.residual, ws.preconditioned, loopFuse);
        const double beta = preDot / rz;
        rz = preDot;
        forLidBlocksTeam(n, tid, teamSize, [&](int, int first, int last) {
            for (int i = first; i < last; ++i)
                dirPtr[i] = prePtr[i] + dirPtr[i] * beta;
        });
        barrier.sync(teamSize);
    }

    const double maxSq = applyAndResidualTeam(false, pA);
    if (maxSq > toleranceSquared) {
        if (tid == 0) outError = "lid membrane did not converge to the force tolerance";
        return -1;
    }
    return iters;
}

int solveLidMomentumPcg(const LidMomentumGeometry& geometry, LidMomentumWorkspace& ws,
                        std::span<const TangentVector> rhs, std::span<const double> invArea,
                        double toleranceSquared, double tolScale, bool rebuildMg, core::Workers* workers) {
    const grid::IcoGrid& grid = *geometry.grid;
    const int n = grid.cells;
    const size_t blocks = size_t(lidBlockCount(n));
    const size_t partialStride = (blocks + 15u) & ~size_t(15u);
    ws.partialScalar.resize(2 * partialStride);
    ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n));
    ws.direction.resize(size_t(n));
    ws.preconditioned.resize(size_t(n));
    ws.mg.ensure(geometry.multigrid);

    core::Workers* cgWorkers = n >= LidParallelCells ? workers : nullptr;
    int sharedIters = 0;
    const char* sharedError = nullptr;
    auto runBody = [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
        const int iters = solveLidMomentumPcgTeam(geometry, ws, rhs, invArea, toleranceSquared,
                                                  tolScale, rebuildMg, tid, teamSize, barrier, sharedError);
        if (tid == 0) sharedIters = iters;
    };

    if (cgWorkers) {
        // Cap spin-barrier persistent team at 8 threads: balances authoritative L5's 41 blocks
        // while leaving OS/compositor headroom on desktop P-cores to avoid barrier preemption convoys.
        const int maxP = std::min(8, int(cgWorkers->threads()) + 1);
        cgWorkers->runTeam(maxP, runBody);
    } else {
        core::Workers::TeamBarrier local;
        runBody(0, 1, local);
    }
    if (sharedError) throw std::runtime_error(sharedError);
    return sharedIters;
}

} // namespace derivean::rheology
