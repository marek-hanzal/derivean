// Exact double-precision Galerkin coarsening A_c = P^T A_f P and float32 AoSoA-4 smoother row setup.
// Brandt (1977), Trottenberg et al. (2001).
#include "rheology/fn/LidMultigridInternal.hpp"

#include <array>

namespace derivean::rheology {
namespace {

inline Block2x2 colToBlock(const ColBlock2x2& c) {
    return {c.c0x, c.c1x, c.c0y, c.c1y};
}

inline Block2x2 fetchEdge(std::span<const Block2x2> edges, int32_t index, uint8_t flip) {
    return flip ? transposeBlock(edges[size_t(index)]) : edges[size_t(index)];
}

void buildRows4Range(const grid::IcoGrid& grid, std::span<const Block2x2> diag,
                     std::span<const Block2x2> edges, std::vector<LidRow4F32>& rows4,
                     std::vector<ColBlock2x2F32>& invDiag, int first, int last) {
    for (int i = first; i < last; ++i) {
        LidRow4F32& grp = rows4[size_t(i >> 2)];
        const int lane = i & 3;
        const Block2x2& d = diag[size_t(i)];
        writeLidRow4Tap(grp, 0, lane, ColBlock2x2F32::fromNormal(d));
        invDiag[size_t(i)] = invertBlockToColF32(d);
        const uint8_t deg = grid.degree[size_t(i)];
        const auto& nbrs = grid.neighbors[size_t(i)];
        const auto& cEdges = grid.cellEdges[size_t(i)];
        for (int k = 0; k < deg; ++k) {
            const int j = nbrs[k];
            const Block2x2& e = edges[size_t(cEdges[k])];
            writeLidRow4Tap(grp, k + 1, lane,
                            (i < j) ? ColBlock2x2F32::fromNormal(e) : ColBlock2x2F32::fromTransposed(e));
        }
        for (int k = deg; k < 6; ++k) zeroLidRow4Tap(grp, k + 1, lane);
    }
}

void coarsenVertexRange(const MgTransition& tr, bool fromFine, std::span<const LidRow> fineRows,
                        std::span<const Block2x2> fDiag, std::span<const Block2x2> fEdges,
                        std::vector<Block2x2>& cDiag, int first, int last) {
    const auto fetchDiag = [&](int32_t idx) -> Block2x2 {
        return fromFine ? colToBlock(fineRows[size_t(idx)].diag) : fDiag[size_t(idx)];
    };
    for (int u = first; u < last; ++u) {
        Block2x2 diag = fetchDiag(u);
        const auto& g = tr.vertexGather[size_t(u)];
        for (int k = 0; k < g.deg; ++k) {
            const Block2x2& Rk = g.rmu[k];
            diag.add(mulBlockTL(Rk, mulBlock(fetchDiag(g.midFine[k]), Rk)));
            diag.addSym(mulBlock(fEdges[size_t(g.edgeUM[k])], Rk));
            const int kNext = (k + 1 == g.deg) ? 0 : k + 1;
            const Block2x2 Kmm = fetchEdge(fEdges, g.edgeMM[k], g.mmFlip[k]);
            diag.addSym(mulBlockTL(Rk, mulBlock(Kmm, g.rmu[kNext])));
        }
        const double symOff = 0.5 * (diag.xy + diag.yx);
        diag.xy = diag.yx = symOff;
        cDiag[size_t(u)] = diag;
    }
}

void coarsenEdgeRange(const MgTransition& tr, bool fromFine, std::span<const LidRow> fineRows,
                      std::span<const Block2x2> fDiag, std::span<const Block2x2> fEdges,
                      std::vector<Block2x2>& cEdges, int first, int last) {
    const auto fetchDiag = [&](int32_t idx) -> Block2x2 {
        return fromFine ? colToBlock(fineRows[size_t(idx)].diag) : fDiag[size_t(idx)];
    };
    // Factor common left-transpose factors (g.rmu^T and wing.rUW_u^T) to cut 15 -> 11 2x2 matmuls/edge.
    for (int e = first; e < last; ++e) {
        const auto& g = tr.edgeGather[size_t(e)];
        Block2x2 off = mulBlock(fEdges[size_t(g.edgeUM)], g.rmv);
        Block2x2 rmuTerm = mulBlock(fetchDiag(g.midFine), g.rmv);
        rmuTerm.add(transposeBlock(fEdges[size_t(g.edgeVM)]));
        for (int t = 0; t < 2; ++t) {
            const auto& wing = g.wing[t];
            const Block2x2 K12 = fetchEdge(fEdges, wing.edgeUW_VW, wing.flipUW_VW);
            const Block2x2 K1m = fetchEdge(fEdges, wing.edgeUW_M, wing.flipUW_M);
            const Block2x2 Km2 = fetchEdge(fEdges, wing.edgeM_VW, wing.flipM_VW);
            Block2x2 uwTerm = mulBlock(K12, wing.rVW_v);
            uwTerm.add(mulBlock(K1m, g.rmv));
            off.add(mulBlockTL(wing.rUW_u, uwTerm));
            rmuTerm.add(mulBlock(Km2, wing.rVW_v));
        }
        off.add(mulBlockTL(g.rmu, rmuTerm));
        cEdges[size_t(e)] = off;
    }
}

} // namespace

void setupLidMultigridTeam(const LidMultigridHierarchy& mg,
                           std::span<const LidRow> fineRows,
                           std::span<const Block2x2> fineEdges,
                           LidMultigridWorkspace& ws,
                           int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
    const int L = mg.topLevel();
    for (int l = L - 1; l >= 0; --l) {
        const grid::IcoGrid& cGrid = mg.gridAt(l);
        const auto& tr = mg.transitions[size_t(l)];
        const bool fromFine = (l + 1 == L);
        const auto fDiag = fromFine ? std::span<const Block2x2>{} : std::span<const Block2x2>(ws.levels[size_t(l + 1)].diag);
        const auto fEdges = fromFine ? fineEdges : std::span<const Block2x2>(ws.levels[size_t(l + 1)].edges);
        auto& cData = ws.levels[size_t(l)];
        const bool parCells = cGrid.cells >= MgSetupParallelCells;
        const bool parEdges = int(cGrid.edges.size()) >= MgSetupParallelEdges;

        if (parCells) {
            forLidBlocksTeam(cGrid.cells, tid, teamSize, [&](int, int first, int last) {
                coarsenVertexRange(tr, fromFine, fineRows, fDiag, fEdges, cData.diag, first, last);
            });
        } else if (tid == 0) {
            coarsenVertexRange(tr, fromFine, fineRows, fDiag, fEdges, cData.diag, 0, cGrid.cells);
        }

        if (parEdges) {
            forLidBlocksTeam(int(cGrid.edges.size()), tid, teamSize, [&](int, int first, int last) {
                coarsenEdgeRange(tr, fromFine, fineRows, fDiag, fEdges, cData.edges, first, last);
            });
        } else if (tid == 0) {
            coarsenEdgeRange(tr, fromFine, fineRows, fDiag, fEdges, cData.edges, 0, int(cGrid.edges.size()));
        }

        if (parCells || parEdges) barrier.sync(teamSize);

        if (l >= 1) {
            if (tid == 0 && !cData.rows4.empty() && (cGrid.cells & 3) != 0) cData.rows4.back() = {};
            if (parCells) {
                if ((cGrid.cells & 3) != 0) barrier.sync(teamSize);
                forLidBlocksTeam(cGrid.cells, tid, teamSize, [&](int, int first, int last) {
                    buildRows4Range(cGrid, cData.diag, cData.edges, cData.rows4, cData.invDiag, first, last);
                });
                barrier.sync(teamSize);
            } else if (tid == 0) {
                buildRows4Range(cGrid, cData.diag, cData.edges, cData.rows4, cData.invDiag, 0, cGrid.cells);
            }
        }
    }
    if (tid == 0) {
        if (L == 0) {
            std::array<Block2x2, 12> l0Diag{};
            for (size_t i = 0; i < 12; ++i) l0Diag[i] = colToBlock(fineRows[i].diag);
            factorL0Cholesky(mg.gridAt(0), l0Diag, fineEdges, ws.l0Factor, ws.l0Factored);
        } else {
            factorL0Cholesky(mg.gridAt(0), ws.levels[0].diag, ws.levels[0].edges, ws.l0Factor, ws.l0Factored);
        }
    }
    barrier.sync(teamSize);
}

void setupLidMultigrid(const LidMultigridHierarchy& mg,
                       std::span<const LidRow> fineRows,
                       std::span<const Block2x2> fineEdges,
                       LidMultigridWorkspace& ws, core::Workers* workers) {
    ws.ensure(mg);
    const int L = mg.topLevel();
    for (int l = L - 1; l >= 0; --l) {
        const grid::IcoGrid& cGrid = mg.gridAt(l);
        const auto& tr = mg.transitions[size_t(l)];
        const bool fromFine = (l + 1 == L);
        const auto fDiag = fromFine ? std::span<const Block2x2>{} : std::span<const Block2x2>(ws.levels[size_t(l + 1)].diag);
        const auto fEdges = fromFine ? fineEdges : std::span<const Block2x2>(ws.levels[size_t(l + 1)].edges);
        auto& cData = ws.levels[size_t(l)];
        core::Workers* cellWorkers = cGrid.cells >= MgSetupParallelCells ? workers : nullptr;
        core::Workers* edgeWorkers = int(cGrid.edges.size()) >= MgSetupParallelEdges ? workers : nullptr;

        forLidBlocks(cGrid.cells, cellWorkers, [&](int, int first, int last) {
            coarsenVertexRange(tr, fromFine, fineRows, fDiag, fEdges, cData.diag, first, last);
        });
        forLidBlocks(int(cGrid.edges.size()), edgeWorkers, [&](int, int first, int last) {
            coarsenEdgeRange(tr, fromFine, fineRows, fDiag, fEdges, cData.edges, first, last);
        });
        // Convert exact double Galerkin coarse level to AoSoA-4 float32 LidRow4F32 + invDiag.
        if (l >= 1) buildLidRows4F32(cGrid, cData.diag, cData.edges, cData.rows4, cData.invDiag, cellWorkers);
    }
    if (L == 0) {
        std::array<Block2x2, 12> l0Diag{};
        for (size_t i = 0; i < 12; ++i) l0Diag[i] = colToBlock(fineRows[i].diag);
        factorL0Cholesky(mg.gridAt(0), l0Diag, fineEdges, ws.l0Factor, ws.l0Factored);
    } else {
        factorL0Cholesky(mg.gridAt(0), ws.levels[0].diag, ws.levels[0].edges, ws.l0Factor, ws.l0Factored);
    }
}

void setupLidMultigrid(const LidMultigridHierarchy& mg,
                       std::span<const Block2x2> fineDiag,
                       std::span<const Block2x2> fineEdges,
                       LidMultigridWorkspace& ws, core::Workers* workers) {
    std::vector<LidRow> rows(fineDiag.size());
    for (size_t i = 0; i < fineDiag.size(); ++i) rows[i].diag = ColBlock2x2::fromNormal(fineDiag[i]);
    setupLidMultigrid(mg, rows, fineEdges, ws, workers);
}

} // namespace derivean::rheology
