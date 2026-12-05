// Mixed-precision geometric multigrid V-cycle preconditioner with persistent-team synchronization
// and symmetric 2-step Chebyshev smoothing. Brandt (1977), Trottenberg et al. (2001).
#include "rheology/fn/LidMultigridInternal.hpp"

#include <algorithm>

namespace derivean::rheology {

double applyLidMultigridVcycleTeam(const LidMultigridHierarchy& mg,
                                   std::span<const LidRow4F32> fineRows4,
                                   std::span<const ColBlock2x2F32> fineInvDiag,
                                   LidMultigridWorkspace& ws,
                                   std::span<const TangentVector> rhs,
                                   std::span<TangentVector> out,
                                   int tid, int teamSize, core::Workers::TeamBarrier& barrier,
                                   bool finePreStep1Ready) {
    const int L = mg.topLevel();
    if (L == 0) {
        if (tid == 0) {
            if (ws.l0Factored) {
                solveL0Cholesky(ws.l0Factor, rhs, out);
            } else {
                for (size_t i = 0; i < out.size(); ++i) {
                    const TangentVectorF32 v = fineInvDiag[i].apply({float(rhs[i].x), float(rhs[i].y)});
                    out[i] = {double(v.x), double(v.y)};
                }
            }
            double acc = 0.0;
            for (size_t i = 0; i < out.size(); ++i) acc += dot(rhs[i], out[i]);
            ws.blockDot[0] = acc;
        }
        barrier.sync(teamSize);
        return ws.blockDot[0];
    }

    // Highest coarse level that runs serially on tid=0 (all levels <= serialTop execute
    // without barriers in one L1-resident burst).
    int serialTop = 0;
    for (int l = 1; l <= L; ++l) {
        if (mg.gridAt(l).cells < MgTeamParallelCells) serialTop = l;
    }

    // Downward parallel leg: L -> serialTop + 1.
    for (int l = L; l > serialTop; --l) {
        const grid::IcoGrid& g = mg.gridAt(l);
        const auto rows4 = (l == L) ? fineRows4 : std::span<const LidRow4F32>(ws.levels[size_t(l)].rows4);
        const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
        const auto& nbr4 = mg.levelNbr4[size_t(l)];
        auto& b = ws.levels[size_t(l)].b;
        auto& u = ws.levels[size_t(l)].u;
        auto& tmp = ws.levels[size_t(l)].tmp;
        auto& res = ws.levels[size_t(l)].res;

        if (l == L && !finePreStep1Ready) {
            forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const TangentVectorF32 bi{float(rhs[size_t(i)].x), float(rhs[size_t(i)].y)};
                    b[size_t(i)] = bi;
                    tmp[size_t(i)] = invDiag[size_t(i)].apply(bi) * ChebOmega1;
                }
            });
            barrier.sync(teamSize);
        }
        forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
            spmvSmoothStepF32Range(first, last, rows4.data(), invDiag.data(), nbr4.data(),
                                   b.data(), tmp.data(), u.data(), ChebOmega2);
        });
        barrier.sync(teamSize);
        forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
            spmvResidualF32Range(first, last, rows4.data(), nbr4.data(), b.data(), u.data(), res.data());
        });
        barrier.sync(teamSize);

        const grid::IcoGrid& cGrid = mg.gridAt(l - 1);
        if (l - 1 > serialTop) {
            forLidBlocksTeam(cGrid.cells, tid, teamSize, [&](int, int first, int last) {
                restrictLidMultigridLevel(mg, ws, l, first, last);
            });
            barrier.sync(teamSize);
        } else if (tid == 0) {
            restrictLidMultigridLevel(mg, ws, l, 0, cGrid.cells);
        }
    }

    // Serial coarse V-cycle on tid=0: serialTop -> 0 -> serialTop (zero barriers).
    if (tid == 0) {
        for (int l = serialTop; l >= 1; --l) {
            const grid::IcoGrid& g = mg.gridAt(l);
            const auto rows4 = (l == L) ? fineRows4 : std::span<const LidRow4F32>(ws.levels[size_t(l)].rows4);
            const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
            const auto& nbr4 = mg.levelNbr4[size_t(l)];
            auto& b = ws.levels[size_t(l)].b;
            auto& u = ws.levels[size_t(l)].u;
            auto& tmp = ws.levels[size_t(l)].tmp;
            auto& res = ws.levels[size_t(l)].res;
            if (l == L && !finePreStep1Ready) {
                for (int i = 0; i < g.cells; ++i) {
                    const TangentVectorF32 bi{float(rhs[size_t(i)].x), float(rhs[size_t(i)].y)};
                    b[size_t(i)] = bi;
                    tmp[size_t(i)] = invDiag[size_t(i)].apply(bi) * ChebOmega1;
                }
            }
            spmvSmoothStepF32Range(0, g.cells, rows4.data(), invDiag.data(), nbr4.data(),
                                   b.data(), tmp.data(), u.data(), ChebOmega2);
            spmvResidualF32Range(0, g.cells, rows4.data(), nbr4.data(), b.data(), u.data(), res.data());
            restrictLidMultigridLevel(mg, ws, l, 0, mg.gridAt(l - 1).cells);
        }

        if (ws.l0Factored) {
            solveL0Cholesky(ws.l0Factor, std::span<const TangentVectorF32>(ws.levels[0].b).first(12),
                            std::span<TangentVectorF32>(ws.levels[0].u).first(12));
        } else {
            for (int i = 0; i < 12; ++i) {
                const ColBlock2x2F32 inv0 = invertBlockToColF32(ws.levels[0].diag[size_t(i)]);
                ws.levels[0].u[size_t(i)] = inv0.apply(ws.levels[0].b[size_t(i)]);
            }
        }

        for (int l = 1; l <= serialTop; ++l) {
            const grid::IcoGrid& g = mg.gridAt(l);
            const auto rows4 = (l == L) ? fineRows4 : std::span<const LidRow4F32>(ws.levels[size_t(l)].rows4);
            const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
            const auto& nbr4 = mg.levelNbr4[size_t(l)];
            const auto& b = ws.levels[size_t(l)].b;
            auto& u = ws.levels[size_t(l)].u;
            auto& tmp = ws.levels[size_t(l)].tmp;
            prolongLidMultigridLevel(mg, ws, l, 0, g.cells);
            spmvSmoothStepF32Range(0, g.cells, rows4.data(), invDiag.data(), nbr4.data(),
                                   b.data(), u.data(), tmp.data(), ChebOmega2);
            if (l == L) {
                ws.blockDot[0] = spmvSmoothStepToDoubleDotRange(0, g.cells, rows4.data(), invDiag.data(), nbr4.data(),
                                                                b.data(), rhs.data(), tmp.data(), out.data(), ChebOmega1);
            } else {
                spmvSmoothStepF32Range(0, g.cells, rows4.data(), invDiag.data(), nbr4.data(),
                                       b.data(), tmp.data(), u.data(), ChebOmega1);
            }
        }
    }
    barrier.sync(teamSize);
    if (serialTop == L) return ws.blockDot[0];

    // Upward parallel leg: serialTop + 1 -> L.
    for (int l = serialTop + 1; l <= L; ++l) {
        const grid::IcoGrid& g = mg.gridAt(l);
        const auto rows4 = (l == L) ? fineRows4 : std::span<const LidRow4F32>(ws.levels[size_t(l)].rows4);
        const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
        const auto& nbr4 = mg.levelNbr4[size_t(l)];
        const auto& b = ws.levels[size_t(l)].b;
        auto& u = ws.levels[size_t(l)].u;
        auto& tmp = ws.levels[size_t(l)].tmp;

        forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
            prolongLidMultigridLevel(mg, ws, l, first, last);
        });
        barrier.sync(teamSize);

        if (l == L) {
            forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
                spmvSmoothStepF32Range(first, last, rows4.data(), invDiag.data(), nbr4.data(),
                                       b.data(), u.data(), tmp.data(), ChebOmega2);
            });
            barrier.sync(teamSize);
            forLidBlocksTeam(g.cells, tid, teamSize, [&](int block, int first, int last) {
                ws.blockDot[size_t(block)] = spmvSmoothStepToDoubleDotRange(
                    first, last, rows4.data(), invDiag.data(), nbr4.data(),
                    b.data(), rhs.data(), tmp.data(), out.data(), ChebOmega1);
            });
            barrier.sync(teamSize);
            double total = 0.0;
            const int blocks = lidBlockCount(g.cells);
            for (int block = 0; block < blocks; ++block) total += ws.blockDot[size_t(block)];
            return total;
        }
        forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
            spmvSmoothStepF32Range(first, last, rows4.data(), invDiag.data(), nbr4.data(),
                                   b.data(), u.data(), tmp.data(), ChebOmega2);
        });
        barrier.sync(teamSize);
        forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
            spmvSmoothStepF32Range(first, last, rows4.data(), invDiag.data(), nbr4.data(),
                                   b.data(), tmp.data(), u.data(), ChebOmega1);
        });
        barrier.sync(teamSize);
    }
    return 0.0;
}

double applyLidMultigridVcycle(const LidMultigridHierarchy& mg,
                               std::span<const LidRow4F32> fineRows4,
                               std::span<const ColBlock2x2F32> fineInvDiag,
                               LidMultigridWorkspace& ws,
                               std::span<const TangentVector> rhs,
                               std::span<TangentVector> out,
                               core::Workers* workers,
                               bool finePreStep1Ready) {
    double rz = 0.0;
    const int n = mg.gridAt(mg.topLevel()).cells;
    if (workers && n >= MgTeamParallelCells) {
        const int maxP = std::min(8, int(workers->threads()) + 1);
        workers->runTeam(maxP, [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
            const double localDot = applyLidMultigridVcycleTeam(mg, fineRows4, fineInvDiag, ws, rhs, out,
                                                                tid, teamSize, barrier, finePreStep1Ready);
            if (tid == 0) rz = localDot;
        });
    } else {
        core::Workers::TeamBarrier local;
        rz = applyLidMultigridVcycleTeam(mg, fineRows4, fineInvDiag, ws, rhs, out,
                                         0, 1, local, finePreStep1Ready);
    }
    return rz;
}

} // namespace derivean::rheology
