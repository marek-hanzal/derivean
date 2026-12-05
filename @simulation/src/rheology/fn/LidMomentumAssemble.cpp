// Incremental delta P1 thin-sheet membrane assembly (fused LidRow + AoSoA-4 LidRow4F32 + invDiag)
// and prepared momentum solve dispatch.
#include "rheology/fn/LidMomentumInternal.hpp"

#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <stdexcept>

namespace derivean::rheology {

void assembleLidMomentumTeam(const grid::IcoGrid& grid, const double* __restrict lenSqPtr,
                             std::span<const geometry::Vec3> velocity,
                             const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                             LidMomentumWorkspace& ws, bool reuseTangentVelocity,
                             int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
    const int cells = grid.cells;
    const size_t triCount = grid.triangles.size();
    const size_t edgeCount = grid.edges.size();
    const size_t row4Groups = size_t((cells + 3) / 4);
    const auto& frames = geometry.frame;

    profile::StepProfile* prof = (tid == 0) ? profile::activeProfile() : nullptr;
    profile::ScopedTimer asmTimer(prof ? &prof->lidAssembleUs : nullptr);

    const bool canDeltaAsm = reuseTangentVelocity && ws.assembledGrid == &grid && &forcing == &ws.forcing;
    double* __restrict asmLenPtr = ws.assembledLenSq.data();
    double* __restrict invLenPtr = ws.invLengthSquared.data();
    uint8_t* __restrict cellChangedPtr = canDeltaAsm ? ws.cellChanged.data() : nullptr;
    if (canDeltaAsm) {
        forLidBlocksTeamCyclic(cells, tid, teamSize, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                const double lNew = lenSqPtr[i];
                if (lNew == asmLenPtr[i]) {
                    cellChangedPtr[i] = 0;
                } else {
                    cellChangedPtr[i] = 1;
                    asmLenPtr[i] = lNew;
                    invLenPtr[i] = lNew > 0.0 ? 1.0 / lNew : 0.0;
                }
            }
        });
    } else {
        forLidBlocksTeamCyclic(cells, tid, teamSize, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                const double lNew = lenSqPtr[i];
                asmLenPtr[i] = lNew;
                invLenPtr[i] = lNew > 0.0 ? 1.0 / lNew : 0.0;
            }
        });
    }
    barrier.sync(teamSize);

    const auto* __restrict triVertsPtr = geometry.triVerts.data();
    forLidBlocksTeamCyclic(int(triCount), tid, teamSize, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (!forcing.triActive[size_t(i)]) {
                if (canDeltaAsm) {
                    const bool changed = ws.triangles[size_t(i)].weight != 0.0 || ws.triangles[size_t(i)].scaledLen != 0.0;
                    ws.triChanged[size_t(i)] = changed ? 1 : 0;
                    if (!changed) continue;
                }
                ws.triangles[size_t(i)] = {};
                continue;
            }
            const auto [a, b, c] = triVertsPtr[i];
            if (canDeltaAsm && !cellChangedPtr[a] && !cellChangedPtr[b] && !cellChangedPtr[c]) {
                ws.triChanged[size_t(i)] = 0;
                continue;
            }
            const double scaledLen = harmonicTriLengthFromInv(invLenPtr[a], invLenPtr[b], invLenPtr[c])
                                   * forcing.triCompliance[size_t(i)];
            const double wNew = geometry.triTwiceArea[size_t(i)] * scaledLen;
            if (canDeltaAsm) {
                const bool changed = (wNew != ws.triangles[size_t(i)].weight)
                                  || (scaledLen != ws.triangles[size_t(i)].scaledLen);
                ws.triChanged[size_t(i)] = changed ? 1 : 0;
                if (!changed) continue;
            }
            ws.triangles[size_t(i)] = {wNew, scaledLen};
        }
    });
    if (tid == 0 && !canDeltaAsm && row4Groups > 0 && (cells & 3) != 0) ws.rows4F32.back() = {};
    barrier.sync(teamSize);

    // Sequential edge-shear assembly: unchanged rigid-plate edges only touch 8 B edgeTris.
    const auto* __restrict edgeTrisPtr = geometry.edgeTris.data();
    const EdgeShearBlocks* __restrict edgeShearPtr = geometry.edgeShear.data();
    const Block2x2* __restrict edgeBulkPtr = forcing.edgeBulk.data();
    const TriangleStress* __restrict triPtr = ws.triangles.data();
    const uint8_t* __restrict triChangedPtr = canDeltaAsm ? ws.triChanged.data() : nullptr;
    forLidBlocksTeamCyclic(int(edgeCount), tid, teamSize, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto [triA, triB] = edgeTrisPtr[i];
            if (canDeltaAsm && !triChangedPtr[size_t(triA)] && !triChangedPtr[size_t(triB)]) continue;
            const EdgeShearBlocks& es = edgeShearPtr[size_t(i)];
            const double wA = triPtr[size_t(triA)].weight;
            const double wB = triPtr[size_t(triB)].weight;
            const Block2x2& bk = edgeBulkPtr[size_t(i)];
            ws.edgeBlocks[size_t(i)] = {
                bk.xx + wA * es.shearA.xx + wB * es.shearB.xx,
                bk.xy + wA * es.shearA.xy + wB * es.shearB.xy,
                bk.yx + wA * es.shearA.yx + wB * es.shearB.yx,
                bk.yy + wA * es.shearA.yy + wB * es.shearB.yy
            };
        }
    });
    barrier.sync(teamSize);

    // Fused cell assembly: keep ws.rows, AoSoA-4 ws.rows4F32, and ws.invDiagF32 in sync,
    // skipping unchanged rigid plate interior cells when none of their incident triangles changed.
    const Block2x2* __restrict edgeBlocksPtr = ws.edgeBlocks.data();
    const auto* __restrict cellFaceIdxPtr = geometry.cellFaceIdx.data();
    forLidBlocksTeamCyclic(cells, tid, teamSize, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& faceIdx = cellFaceIdxPtr[i];
            const uint8_t deg = grid.degree[size_t(i)];
            bool anyChanged = !canDeltaAsm;
            if (!anyChanged) {
                for (int side = 0; side < deg; ++side) {
                    if (triChangedPtr[size_t(faceIdx[side])]) { anyChanged = true; break; }
                }
            }
            if (anyChanged) {
                const Block2x2& base = forcing.diagBase[size_t(i)];
                double dxx = base.xx, dxy = base.xy, dyy = base.yy;
                const auto& dShear = geometry.cellDiagShear[size_t(i)];
                for (int side = 0; side < deg; ++side) {
                    const double w = triPtr[size_t(faceIdx[side])].weight;
                    dxx += w * dShear[side].xx;
                    dxy += w * dShear[side].xy;
                    dyy += w * dShear[side].yy;
                }
                const Block2x2 diagonal{dxx, dxy, dxy, dyy};
                LidRow& row = ws.rows[size_t(i)];
                LidRow4F32& grp = ws.rows4F32[size_t(i >> 2)];
                const int lane = i & 3;
                row.diag = ColBlock2x2::fromNormal(diagonal);
                writeLidRow4Tap(grp, 0, lane, ColBlock2x2F32::fromNormal(diagonal));
                ws.invDiagF32[size_t(i)] = invertBlockToColF32(diagonal);
                const auto& nbrs = grid.neighbors[size_t(i)];
                const auto& cEdges = grid.cellEdges[size_t(i)];
                for (int k = 0; k < deg; ++k) {
                    const int j = nbrs[k];
                    const Block2x2& e = edgeBlocksPtr[size_t(cEdges[k])];
                    if (i < j) {
                        row.off[size_t(k)] = ColBlock2x2::fromNormal(e);
                        writeLidRow4Tap(grp, k + 1, lane, ColBlock2x2F32::fromNormal(e));
                    } else {
                        row.off[size_t(k)] = ColBlock2x2::fromTransposed(e);
                        writeLidRow4Tap(grp, k + 1, lane, ColBlock2x2F32::fromTransposed(e));
                    }
                }
                for (int k = deg; k < 6; ++k) {
                    row.off[size_t(k)] = {};
                    zeroLidRow4Tap(grp, k + 1, lane);
                }
            }

            if (!forcing.cellCoupled[size_t(i)])
                ws.tangentVelocity[size_t(i)] = forcing.rhs[size_t(i)] * (1.0 / forcing.dragArea[size_t(i)]);
            else if (!reuseTangentVelocity)
                ws.tangentVelocity[size_t(i)] = frames[size_t(i)].coordinates(velocity[size_t(i)]);
        }
    });
    if (tid == 0) ws.assembledGrid = &grid;
    barrier.sync(teamSize);
}

void solveLidMomentumPrepared(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                              std::span<geometry::Vec3> velocity, core::Workers* workers, std::span<LidStrain> strain,
                              const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                              LidMomentumWorkspace& ws, const LidSolveOptions& options) {
    const int cells = grid.cells;
    if (cells == 0) return;
    const bool reuseVel = options.reuseTangentVelocity && ws.tangentVelocity.size() == size_t(cells);
    prepareLidMomentumTeamWorkspace(grid, geometry, ws, options.recoverShear);

    const double scale = std::max(1.0e-6, options.tolScale);
    const double tolSq = forcing.toleranceSquared * scale * scale;
    int sharedIters = 0;
    const char* sharedError = nullptr;
    auto runBody = [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
        assembleLidMomentumTeam(grid, lengthSquared.data(), velocity, geometry, forcing, ws,
                                reuseVel, tid, teamSize, barrier);
        const int iters = solveLidMomentumPcgTeam(geometry, ws, forcing.rhs, forcing.invArea,
                                                  tolSq, scale, options.rebuildPreconditioner,
                                                  tid, teamSize, barrier, sharedError);
        if (tid == 0) sharedIters = iters;
        if (iters < 0) return;
        if (options.writeBackVelocity) {
            forLidBlocksTeamCyclic(cells, tid, teamSize, [&](int, int first, int last) {
                for (int i = first; i < last; ++i)
                    velocity[size_t(i)] = geometry.frame[size_t(i)].vector(ws.tangentVelocity[size_t(i)]);
            });
            barrier.sync(teamSize);
        }
        if (!strain.empty()) {
            profile::StepProfile* prof = (tid == 0) ? profile::activeProfile() : nullptr;
            profile::ScopedTimer strainTimer(prof ? &prof->lidStrainUs : nullptr);
            recoverLidMomentumStrainTeam(grid, geometry, ws.triangles, ws.tangentVelocity, strain,
                                         ws.triStrain, ws.squared, ws.squaredNoShear,
                                         ws.invLengthSquared, options.recoverShear,
                                         tid, teamSize, barrier);
        }
    };

    core::Workers* solveWorkers = cells >= LidParallelCells ? workers : nullptr;
    if (solveWorkers) {
        const int maxP = std::min(8, int(solveWorkers->threads()) + 1);
        solveWorkers->runTeam(maxP, runBody);
    } else {
        core::Workers::TeamBarrier local;
        runBody(0, 1, local);
    }
    if (sharedError) throw std::runtime_error(sharedError);
    if (options.cgItersOut) *options.cgItersOut = sharedIters;
    if (strain.empty()) ws.triStrain.clear();
}

} // namespace derivean::rheology
