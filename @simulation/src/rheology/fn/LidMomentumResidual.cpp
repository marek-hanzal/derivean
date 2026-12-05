// Delta-only cached-strain and standalone direct force-residual evaluation for the P1 membrane.
#include "rheology/fn/LidMomentumInternal.hpp"

#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::rheology {
namespace {

inline double membraneProduct(double weight, double bulkWeight, PlanarStrain a, PlanarStrain b) {
    const double traceProduct = (a.xx + a.yy) * (b.xx + b.yy);
    return weight * (a.xx * b.xx + a.yy * b.yy + 2.0 * a.xy * b.xy + traceProduct)
         + bulkWeight * traceProduct;
}

} // namespace

double lidMomentumForceErrorDeltaTeam(const grid::IcoGrid& grid, const double* __restrict lenSqPtr,
                                      const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                                      LidMomentumWorkspace& ws,
                                      int tid, int teamSize, core::Workers::TeamBarrier& barrier,
                                      bool evalInvPrepared) {
    profile::StepProfile* prof = (tid == 0) ? profile::activeProfile() : nullptr;
    profile::ScopedTimer errTimer(prof ? &prof->lidForceErrUs : nullptr);
    const int cells = grid.cells;
    const size_t triCount = grid.triangles.size();
    const int blocks = lidBlockCount(cells);

    // Exact delta residual: r_new = r_old - (A_new - A_old) u_k.
    // Cell-change mask skips 75-85% of reciprocal & harmonic-mean divisions in rigid plate interiors.
    const bool canReuseAsm = ws.assembledGrid == &grid && &forcing == &ws.forcing;
    const double* __restrict asmLenPtr = canReuseAsm ? ws.assembledLenSq.data() : nullptr;
    const double* __restrict asmInvPtr = canReuseAsm ? ws.invLengthSquared.data() : nullptr;
    double* __restrict evalInvPtr = ws.evalInvLenSq.data();
    uint8_t* __restrict cellChangedPtr = canReuseAsm ? ws.cellChanged.data() : nullptr;
    if (!evalInvPrepared) {
        if (canReuseAsm) {
            forLidBlocksTeamCyclic(cells, tid, teamSize, [&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const double lNew = lenSqPtr[i];
                    if (lNew == asmLenPtr[i]) {
                        cellChangedPtr[i] = 0;
                        evalInvPtr[i] = asmInvPtr[i];
                    } else {
                        cellChangedPtr[i] = 1;
                        evalInvPtr[i] = lNew > 0.0 ? 1.0 / lNew : 0.0;
                    }
                }
            });
        } else {
            forLidBlocksTeamCyclic(cells, tid, teamSize, [&](int, int first, int last) {
                for (int i = first; i < last; ++i)
                    evalInvPtr[i] = lenSqPtr[i] > 0.0 ? 1.0 / lenSqPtr[i] : 0.0;
            });
        }
        barrier.sync(teamSize);
    }

    const auto* __restrict triVertsPtr = geometry.triVerts.data();
    forLidBlocksTeamCyclic(int(triCount), tid, teamSize, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (!forcing.triActive[size_t(i)]) { ws.triChanged[size_t(i)] = 0; continue; }
            const auto [a, b, c] = triVertsPtr[i];
            if (canReuseAsm && !cellChangedPtr[a] && !cellChangedPtr[b] && !cellChangedPtr[c]) {
                ws.triChanged[size_t(i)] = 0;
                continue;
            }
            const double scaledLen = harmonicTriLengthFromInv(evalInvPtr[a], evalInvPtr[b], evalInvPtr[c])
                                   * forcing.triCompliance[size_t(i)];
            const double wNew = geometry.triTwiceArea[size_t(i)] * scaledLen;
            const double dw = wNew - ws.triangles[size_t(i)].weight;
            if (dw == 0.0) {
                ws.triChanged[size_t(i)] = 0;
                continue;
            }
            ws.triChanged[size_t(i)] = 1;
            const PlanarStrain eps = ws.triStrain[size_t(i)];
            ws.triDeltaStress[size_t(i)] = {
                dw * (2.0 * eps.xx + eps.yy),
                dw * (eps.xx + 2.0 * eps.yy),
                2.0 * (dw * eps.xy)
            };
        }
    });
    barrier.sync(teamSize);

    const size_t partialStride = (size_t(blocks) + 15u) & ~size_t(15u);
    double* __restrict pA = ws.partialScalar.data();
    double* __restrict pB = pA + partialStride;
    const auto* __restrict cellFaceIdxPtr = geometry.cellFaceIdx.data();
    const auto* __restrict cellBasisPtr = geometry.cellTriBasis.data();
    const PlanarStrain* __restrict deltaStressPtr = ws.triDeltaStress.data();
    const uint8_t* __restrict triChgPtr = ws.triChanged.data();
    float* __restrict cellErrPtr = ws.cellErrorSq.data();
    const double invTolSq = 1.0 / forcing.toleranceSquared;

    const auto evalDeltaResidual = [&](double* __restrict pOut) -> double {
        forLidBlocksTeamCyclic(cells, tid, teamSize, [&](int block, int first, int last) {
            double maxResSq = 0.0;
            for (int i = first; i < last; ++i) {
                TangentVector residual = ws.residual[size_t(i)];
                const auto& faceIdx = cellFaceIdxPtr[i];
                const auto& cBasis = cellBasisPtr[size_t(i)];
                const uint8_t deg = grid.degree[size_t(i)];
                for (int side = 0; side < deg; ++side) {
                    const int face = faceIdx[side];
                    if (!triChgPtr[size_t(face)]) continue;
                    const PlanarStrain& s = deltaStressPtr[size_t(face)];
                    const auto& [x, y] = cBasis[side];
                    residual.x -= s.xx * x.xx + s.yy * x.yy + s.xy * x.xy;
                    residual.y -= s.xx * y.xx + s.yy * y.yy + s.xy * y.xy;
                }
                const double invA = forcing.invArea[size_t(i)];
                const double resSq = dot(residual, residual) * invA * invA;
                cellErrPtr[i] = std::isfinite(resSq) ? float(resSq * invTolSq) : std::numeric_limits<float>::infinity();
                if (!std::isfinite(resSq)) maxResSq = std::numeric_limits<double>::infinity();
                else maxResSq = std::max(maxResSq, resSq);
            }
            pOut[block] = maxResSq;
        });
        barrier.sync(teamSize);
        double maxResSq = 0.0;
        for (int b = 0; b < blocks; ++b) maxResSq = std::max(maxResSq, pOut[b]);
        return maxResSq;
    };

    double maxResSq = evalDeltaResidual(pA);
    // If an inexact inner pass skipped PCG restart() and appears to meet tolerance, refresh
    // ws.residual = rhs - A_old * u exactly before certifying convergence.
    if (!ws.residualExact && maxResSq <= forcing.toleranceSquared && ws.rows.size() == size_t(cells)) {
        const LidRow* __restrict rowPtr = ws.rows.data();
        const auto* __restrict nbrPtr = geometry.multigrid.levelNbr.back().data();
        const TangentVector* __restrict uPtr = ws.tangentVelocity.data();
        const TangentVector* __restrict rhsPtr = forcing.rhs.data();
        TangentVector* __restrict resPtr = ws.residual.data();
        forLidBlocksTeam(cells, tid, teamSize, [&](int, int first, int last) {
            int i = first;
            for (; i + 2 <= last; i += 2) {
                TangentVector v0, v1;
                applyLidRow2(rowPtr[i], rowPtr[i + 1], nbrPtr[i], nbrPtr[i + 1], uPtr, i, i + 1, v0, v1);
                resPtr[i] = rhsPtr[i] - v0;
                resPtr[i + 1] = rhsPtr[i + 1] - v1;
            }
            for (; i < last; ++i)
                resPtr[i] = rhsPtr[i] - applyLidRow(rowPtr[i], nbrPtr[i], uPtr, i);
        });
        barrier.sync(teamSize);
        if (tid == 0) ws.residualExact = true;
        maxResSq = evalDeltaResidual(pB);
    }
    return std::sqrt(maxResSq / forcing.toleranceSquared);
}

double lidMomentumForceErrorPrepared(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                                     std::span<const geometry::Vec3> velocity, core::Workers* workers,
                                     const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                                     LidMomentumWorkspace& ws, bool reuseCachedState) {
    if (grid.cells == 0) return 0.0;
    const size_t triCount = grid.triangles.size();
    core::Workers* workPool = grid.cells >= LidParallelCells ? workers : nullptr;
    const bool canDelta = reuseCachedState
        && ws.tangentVelocity.size() == size_t(grid.cells)
        && ws.residual.size() == size_t(grid.cells)
        && ws.triStrain.size() == triCount
        && ws.triangles.size() == triCount;

    if (canDelta) {
        const size_t blocks = size_t(lidBlockCount(grid.cells));
        const size_t partialStride = (blocks + 15u) & ~size_t(15u);
        ws.evalInvLenSq.resize(size_t(grid.cells));
        ws.cellChanged.resize(size_t(grid.cells));
        ws.triDeltaStress.resize(triCount);
        ws.triChanged.resize(triCount);
        ws.partialScalar.resize(2 * partialStride);
        ws.cellErrorSq.resize(size_t(grid.cells));
        double result = 0.0;
        if (workPool) {
            const int maxP = std::min(8, int(workPool->threads()) + 1);
            workPool->runTeam(maxP, [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
                const double err = lidMomentumForceErrorDeltaTeam(
                    grid, lengthSquared.data(), geometry, forcing, ws, tid, teamSize, barrier);
                if (tid == 0) result = err;
            });
        } else {
            core::Workers::TeamBarrier local;
            result = lidMomentumForceErrorDeltaTeam(
                grid, lengthSquared.data(), geometry, forcing, ws, 0, 1, local);
        }
        return result;
    }

    profile::StepProfile* prof = profile::activeProfile();
    profile::ScopedTimer errTimer(prof ? &prof->lidForceErrUs : nullptr);
    // Standalone direct residual evaluation (used by uncached tests & verification helpers).
    ws.assembledGrid = nullptr;
    ws.tangentVelocity.resize(velocity.size());
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            ws.tangentVelocity[size_t(i)] = geometry.frame[size_t(i)].coordinates(velocity[size_t(i)]);
    });
    ws.triStrain.resize(triCount);
    ws.triangles.resize(triCount);
    forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (!forcing.triActive[size_t(i)]) { ws.triangles[size_t(i)] = {}; continue; }
            const auto [a, b, c] = geometry.triVerts[size_t(i)];
            const double scaledLen = harmonicTriLength(lengthSquared[size_t(a)], lengthSquared[size_t(b)], lengthSquared[size_t(c)])
                                   * forcing.triCompliance[size_t(i)];
            ws.triangles[size_t(i)] = {geometry.triTwiceArea[size_t(i)] * scaledLen, scaledLen};
            ws.triStrain[size_t(i)] = computeFaceStrain(geometry.triVerts[size_t(i)], geometry.triBasis[size_t(i)], ws.tangentVelocity);
        }
    });

    ws.partialScalar.assign(size_t(lidBlockCount(grid.cells)), 0.0);
    forLidBlocks(grid.cells, workPool, [&](int block, int first, int last) {
        double maxResSq = 0.0;
        for (int i = first; i < last; ++i) {
            auto applied = ws.tangentVelocity[size_t(i)] * forcing.dragArea[size_t(i)];
            const auto& cellFaces = geometry.cellFaces[size_t(i)];
            for (int side = 0; side < grid.degree[size_t(i)]; ++side) {
                const int face = cellFaces[side].face;
                if (!forcing.triActive[size_t(face)]) continue;
                const double w = ws.triangles[size_t(face)].weight;
                const double bw = forcing.triBulkWeight[size_t(face)];
                const auto& strain = ws.triStrain[size_t(face)];
                const auto& [x, y] = geometry.triBasis[size_t(face)].basis[cellFaces[side].localVert];
                applied = applied + TangentVector{membraneProduct(w, bw, x, strain), membraneProduct(w, bw, y, strain)};
            }
            const auto residual = forcing.rhs[size_t(i)] - applied;
            const double invA = forcing.invArea[size_t(i)];
            const double resSq = dot(residual, residual) * invA * invA;
            if (!std::isfinite(resSq)) maxResSq = std::numeric_limits<double>::infinity();
            else maxResSq = std::max(maxResSq, resSq);
        }
        ws.partialScalar[size_t(block)] = maxResSq;
    });
    double maxResSq = 0.0;
    for (double v : ws.partialScalar) maxResSq = std::max(maxResSq, v);
    return std::sqrt(maxResSq / forcing.toleranceSquared);
}

} // namespace derivean::rheology
