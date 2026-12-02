// Mixed-precision geometric multigrid V-cycle preconditioner on the nested icosahedral hierarchy
// (540 lines): exact double Galerkin coarsening A_c = P^T A_f P and L0 (24x24) Cholesky preserve
// basal drag M even at K/M > 1e7 (cold planets, Tp <= 1050 K), while the V-cycle smoothers stream
// 112 B float32 LidRowF32 + 16 B invDiag rows for 2x DRAM bandwidth. Brandt (1977), Trottenberg et al. (2001).
#include "sphere/fn/LidMultigrid.hpp"

#include "sphere/fn/IcoGrid.hpp"

#include <cassert>
#include <cmath>
#include <stdexcept>

namespace derivean::sim {
namespace {

// Parallelize multigrid levels with >= 4096 cells (L5 10242, L6 40962); L4 (2562) runs faster serially
// than paying 11 pool barriers per V-cycle across 16 cores.
constexpr int MgParallelCells = 4096;

// Optimal 2-step Chebyshev polynomial smoother weights on [0.35, 3.05].
// Every P1 element stiffness K_T >= 0 couples 3 vertices, so Cauchy-Schwarz guarantees
// lambda_max(D^-1 A) <= 3.0 unconditionally on the fine grid and every Galerkin coarse grid.
// With omega1, omega2 in symmetric order pre/post, M_V^-1 is strictly SPD.
constexpr float ChebLambda1 = float(1.70 + 1.35 * 0.70710678118654752440);
constexpr float ChebLambda2 = float(1.70 - 1.35 * 0.70710678118654752440);
constexpr float ChebOmega1 = LidChebOmega1;
constexpr float ChebOmega2 = 1.0f / ChebLambda2;

void spmvSmoothStepF32(const IcoGrid& grid, std::span<const LidRowF32> rows,
                       std::span<const ColBlock2x2F32> invDiag,
                       std::span<const std::array<int32_t, 6>> nbr,
                       std::span<const TangentVectorF32> b,
                       std::span<const TangentVectorF32> uIn, std::span<TangentVectorF32> uOut,
                       float omega, Workers* workers) {
    Workers* lvlWorkers = grid.cells >= MgParallelCells ? workers : nullptr;
    const TangentVectorF32* __restrict uPtr = uIn.data();
    const TangentVectorF32* __restrict bPtr = b.data();
    TangentVectorF32* __restrict outPtr = uOut.data();
    const LidRowF32* __restrict rowPtr = rows.data();
    const ColBlock2x2F32* __restrict invPtr = invDiag.data();
    const auto* __restrict nbrPtr = nbr.data();
    forLidBlocks(grid.cells, lvlWorkers, [&](int, int first, int last) {
        int i = first;
        for (; i + 4 <= last; i += 4) {
            TangentVectorF32 vals[4];
            applyLidRowF32_4(rowPtr, nbrPtr, uPtr, i, vals);
            for (int r = 0; r < 4; ++r) {
                const int idx = i + r;
                outPtr[idx] = uPtr[idx] + invPtr[idx].apply(bPtr[idx] - vals[r]) * omega;
            }
        }
        for (; i < last; ++i) {
            const LidRowF32& row = rowPtr[i];
            const TangentVectorF32 val = applyLidRowF32(row, nbrPtr[i], uPtr, i);
            outPtr[i] = uPtr[i] + invPtr[i].apply(bPtr[i] - val) * omega;
        }
    });
}

double spmvSmoothStepToDoubleDot(const IcoGrid& grid, std::span<const LidRowF32> rows,
                                 std::span<const ColBlock2x2F32> invDiag,
                                 std::span<const std::array<int32_t, 6>> nbr,
                                 std::span<const TangentVectorF32> bF32,
                                 std::span<const TangentVector> rhsD,
                                 std::span<const TangentVectorF32> uIn, std::span<TangentVector> outD,
                                 float omega, std::vector<double>& blockDot, Workers* workers) {
    Workers* lvlWorkers = grid.cells >= MgParallelCells ? workers : nullptr;
    const int blocks = lidBlockCount(grid.cells);
    blockDot.assign(size_t(blocks), 0.0);
    const TangentVectorF32* __restrict uPtr = uIn.data();
    const TangentVectorF32* __restrict bPtr = bF32.data();
    const TangentVector* __restrict rhsPtr = rhsD.data();
    TangentVector* __restrict outPtr = outD.data();
    const LidRowF32* __restrict rowPtr = rows.data();
    const ColBlock2x2F32* __restrict invPtr = invDiag.data();
    const auto* __restrict nbrPtr = nbr.data();
    forLidBlocks(grid.cells, lvlWorkers, [&](int block, int first, int last) {
        double acc = 0.0;
        int i = first;
        for (; i + 4 <= last; i += 4) {
            TangentVectorF32 vals[4];
            applyLidRowF32_4(rowPtr, nbrPtr, uPtr, i, vals);
            for (int r = 0; r < 4; ++r) {
                const int idx = i + r;
                const TangentVectorF32 ui = uPtr[idx] + invPtr[idx].apply(bPtr[idx] - vals[r]) * omega;
                const TangentVector outVal{double(ui.x), double(ui.y)};
                outPtr[idx] = outVal;
                acc += dot(rhsPtr[idx], outVal);
            }
        }
        for (; i < last; ++i) {
            const LidRowF32& row = rowPtr[i];
            const TangentVectorF32 val = applyLidRowF32(row, nbrPtr[i], uPtr, i);
            const TangentVectorF32 ui = uPtr[i] + invPtr[i].apply(bPtr[i] - val) * omega;
            const TangentVector outVal{double(ui.x), double(ui.y)};
            outPtr[i] = outVal;
            acc += dot(rhsPtr[i], outVal);
        }
        blockDot[size_t(block)] = acc;
    });
    double total = 0.0;
    for (int block = 0; block < blocks; ++block) total += blockDot[size_t(block)];
    return total;
}

void spmvResidualF32(const IcoGrid& grid, std::span<const LidRowF32> rows,
                     std::span<const std::array<int32_t, 6>> nbr,
                     std::span<const TangentVectorF32> b, std::span<const TangentVectorF32> u,
                     std::span<TangentVectorF32> res, Workers* workers) {
    Workers* lvlWorkers = grid.cells >= MgParallelCells ? workers : nullptr;
    const TangentVectorF32* __restrict uPtr = u.data();
    const TangentVectorF32* __restrict bPtr = b.data();
    TangentVectorF32* __restrict resPtr = res.data();
    const LidRowF32* __restrict rowPtr = rows.data();
    const auto* __restrict nbrPtr = nbr.data();
    forLidBlocks(grid.cells, lvlWorkers, [&](int, int first, int last) {
        int i = first;
        for (; i + 4 <= last; i += 4) {
            TangentVectorF32 vals[4];
            applyLidRowF32_4(rowPtr, nbrPtr, uPtr, i, vals);
            for (int r = 0; r < 4; ++r) {
                const int idx = i + r;
                resPtr[idx] = bPtr[idx] - vals[r];
            }
        }
        for (; i < last; ++i) {
            resPtr[i] = bPtr[i] - applyLidRowF32(rowPtr[i], nbrPtr[i], uPtr, i);
        }
    });
}

Block2x2 frameTransfer(const TangentFrame& dst, const TangentFrame& src, double scale) {
    return {dot(dst.x, src.x) * scale, dot(dst.x, src.y) * scale,
            dot(dst.y, src.x) * scale, dot(dst.y, src.y) * scale};
}

std::pair<int32_t, uint8_t> findEdge(const IcoGrid& grid, int32_t a, int32_t b) {
    for (int k = 0; k < grid.degree[a]; ++k) {
        if (grid.neighbors[a][k] == b) {
            return {grid.cellEdges[a][k], uint8_t(a > b ? 1 : 0)};
        }
    }
    throw std::logic_error("lid multigrid expected nested edge not found");
}

inline Block2x2 fetchEdge(std::span<const Block2x2> edges, int32_t index, uint8_t flip) {
    return flip ? transposeBlock(edges[size_t(index)]) : edges[size_t(index)];
}

void factorL0Cholesky(const IcoGrid& l0, std::span<const Block2x2> diag, std::span<const Block2x2> edges,
                      std::array<double, 24 * 24>& L, bool& factored) {
    L.fill(0.0);
    for (int i = 0; i < 12; ++i) {
        const Block2x2& d = diag[size_t(i)];
        const int r = 2 * i;
        L[size_t(r) * 24 + size_t(r)] = d.xx;
        L[size_t(r + 1) * 24 + size_t(r)] = 0.5 * (d.xy + d.yx);
        L[size_t(r + 1) * 24 + size_t(r + 1)] = d.yy;
    }
    for (size_t e = 0; e < l0.edges.size(); ++e) {
        const int u = l0.edges[e].left;
        const int v = l0.edges[e].right; // u < v guaranteed by IcoGrid
        const Block2x2& b = edges[e];
        const int rv = 2 * v, cu = 2 * u;
        L[size_t(rv) * 24 + size_t(cu)] = b.xx;
        L[size_t(rv) * 24 + size_t(cu + 1)] = b.yx;
        L[size_t(rv + 1) * 24 + size_t(cu)] = b.xy;
        L[size_t(rv + 1) * 24 + size_t(cu + 1)] = b.yy;
    }
    factored = true;
    for (int j = 0; j < 24; ++j) {
        double sum = L[size_t(j) * 24 + size_t(j)];
        for (int k = 0; k < j; ++k) {
            const double ljk = L[size_t(j) * 24 + size_t(k)];
            sum -= ljk * ljk;
        }
        if (!(sum > 0.0) || !std::isfinite(sum)) {
            factored = false;
            return;
        }
        const double diagVal = std::sqrt(sum);
        L[size_t(j) * 24 + size_t(j)] = diagVal;
        const double invDiag = 1.0 / diagVal;
        for (int i = j + 1; i < 24; ++i) {
            double s = L[size_t(i) * 24 + size_t(j)];
            for (int k = 0; k < j; ++k) s -= L[size_t(i) * 24 + size_t(k)] * L[size_t(j) * 24 + size_t(k)];
            L[size_t(i) * 24 + size_t(j)] = s * invDiag;
        }
    }
}

template<class VecIn, class VecOut>
void solveL0Cholesky(const std::array<double, 24 * 24>& L, std::span<const VecIn> rhs,
                     std::span<VecOut> out) {
    double y[24];
    for (int i = 0; i < 12; ++i) {
        y[2 * i] = double(rhs[size_t(i)].x);
        y[2 * i + 1] = double(rhs[size_t(i)].y);
    }
    for (int i = 0; i < 24; ++i) {
        double s = y[i];
        for (int k = 0; k < i; ++k) s -= L[size_t(i) * 24 + size_t(k)] * y[k];
        y[i] = s / L[size_t(i) * 24 + size_t(i)];
    }
    for (int i = 23; i >= 0; --i) {
        double s = y[i];
        for (int k = i + 1; k < 24; ++k) s -= L[size_t(k) * 24 + size_t(i)] * y[k];
        y[i] = s / L[size_t(i) * 24 + size_t(i)];
    }
    for (int i = 0; i < 12; ++i)
        out[size_t(i)] = {decltype(out[0].x)(y[2 * i]), decltype(out[0].y)(y[2 * i + 1])};
}

std::vector<std::array<int32_t, 6>> buildNbrTable(const IcoGrid& g) {
    std::vector<std::array<int32_t, 6>> nbr(size_t(g.cells));
    for (int i = 0; i < g.cells; ++i) {
        const uint8_t deg = g.degree[size_t(i)];
        for (int k = 0; k < deg; ++k) nbr[size_t(i)][size_t(k)] = g.neighbors[size_t(i)][k];
        for (int k = deg; k < 6; ++k) nbr[size_t(i)][size_t(k)] = 0;
    }
    return nbr;
}

} // namespace

void LidMultigridWorkspace::ensure(const LidMultigridHierarchy& mg) {
    const size_t numLevels = size_t(mg.topLevel()) + 1;
    if (levels.size() != numLevels) levels.resize(numLevels);
    for (size_t l = 0; l < numLevels; ++l) {
        const IcoGrid& g = mg.gridAt(int(l));
        auto& ld = levels[l];
        const size_t n = size_t(g.cells);
        const size_t e = g.edges.size();
        if (l + 1 < numLevels) {
            if (ld.diag.size() != n) ld.diag.resize(n);
            if (ld.edges.size() != e) ld.edges.resize(e);
        }
        if (ld.u.size() != n) ld.u.resize(n);
        if (ld.b.size() != n) ld.b.resize(n);
        if (ld.tmp.size() != n) ld.tmp.resize(n);
        if (ld.res.size() != n) ld.res.resize(n);
    }
}

LidMultigridHierarchy buildLidMultigridHierarchy(const IcoGrid& fineGrid, std::span<const TangentFrame> frames) {
    LidMultigridHierarchy mg;
    mg.fineGrid = &fineGrid;
    const int L = fineGrid.level;
    mg.coarseGrids.reserve(size_t(L));
    for (int l = 0; l < L; ++l) mg.coarseGrids.push_back(makeIcoGrid(l));
    mg.transitions.resize(size_t(L));
    mg.levelNbr.resize(size_t(L) + 1);
    for (int l = 0; l <= L; ++l) mg.levelNbr[size_t(l)] = buildNbrTable(mg.gridAt(l));
    if (L <= 0) return mg;

    for (int l = 0; l < L; ++l) {
        const IcoGrid& cGrid = mg.gridAt(l);
        const IcoGrid& fGrid = mg.gridAt(l + 1);
        const int32_t coarseN = cGrid.cells;
        const int32_t midCount = fGrid.cells - coarseN;
        assert(midCount == int32_t(cGrid.edges.size()));

        auto& tr = mg.transitions[size_t(l)];
        tr.midpoints.resize(size_t(midCount));
        tr.prolongF32.resize(size_t(midCount));
        std::vector<int32_t> coarseEdgeMid(cGrid.edges.size(), -1);

        for (int32_t m = 0; m < midCount; ++m) {
            const int32_t fIdx = coarseN + m;
            int32_t parents[2]{-1, -1};
            int found = 0;
            for (int k = 0; k < fGrid.degree[size_t(fIdx)]; ++k) {
                const int32_t nb = fGrid.neighbors[size_t(fIdx)][k];
                if (nb < coarseN) {
                    assert(found < 2);
                    parents[found++] = nb;
                }
            }
            assert(found == 2);
            if (parents[0] > parents[1]) std::swap(parents[0], parents[1]);
            const int32_t u = parents[0], v = parents[1];
            // Dividing by ||x_u + x_v|| makes P exact for every 3D rigid rotation omega x x.
            const double invNorm = 1.0 / length(fGrid.centre[size_t(u)] + fGrid.centre[size_t(v)]);
            const Block2x2 ru = frameTransfer(frames[size_t(fIdx)], frames[size_t(u)], invNorm);
            const Block2x2 rv = frameTransfer(frames[size_t(fIdx)], frames[size_t(v)], invNorm);
            tr.midpoints[size_t(m)] = {u, v, ru, rv};
            tr.prolongF32[size_t(m)] = {u, v, ColBlock2x2F32::fromNormal(ru), ColBlock2x2F32::fromNormal(rv)};
            const auto [cEdge, flip] = findEdge(cGrid, u, v);
            (void)flip;
            coarseEdgeMid[size_t(cEdge)] = fIdx;
        }

        const auto rForParent = [&](int32_t midFine, int32_t parent) -> Block2x2 {
            const auto& mp = tr.midpoints[size_t(midFine - coarseN)];
            return mp.u == parent ? mp.ru : mp.rv;
        };

        tr.vertexGather.resize(size_t(coarseN));
        tr.restrictF32.resize(size_t(coarseN));
        for (int32_t u = 0; u < coarseN; ++u) {
            auto& g = tr.vertexGather[size_t(u)];
            auto& rf = tr.restrictF32[size_t(u)];
            g.deg = cGrid.degree[size_t(u)];
            rf.deg = g.deg;
            for (int k = 0; k < g.deg; ++k) {
                const int32_t cEdge = cGrid.cellEdges[size_t(u)][k];
                const int32_t mk = coarseEdgeMid[size_t(cEdge)];
                assert(mk >= coarseN);
                g.midFine[k] = mk;
                rf.midFine[k] = mk;
                const auto [eUM, flipUM] = findEdge(fGrid, u, mk);
                assert(flipUM == 0);
                g.edgeUM[k] = eUM;
                g.rmu[k] = rForParent(mk, u);
                rf.rmuTF32[k] = ColBlock2x2F32::fromTransposed(g.rmu[k]);
            }
            for (int k = 0; k < g.deg; ++k) {
                const int kNext = (k + 1 == g.deg) ? 0 : k + 1;
                const auto [eMM, flipMM] = findEdge(fGrid, g.midFine[k], g.midFine[kNext]);
                g.edgeMM[k] = eMM;
                g.mmFlip[k] = flipMM;
            }
        }

        tr.edgeGather.resize(cGrid.edges.size());
        for (size_t e = 0; e < cGrid.edges.size(); ++e) {
            const auto& ce = cGrid.edges[e];
            const int32_t u = ce.left, v = ce.right; // u < v
            const int32_t m = coarseEdgeMid[e];
            auto& g = tr.edgeGather[e];
            g.midFine = m;
            g.edgeUM = findEdge(fGrid, u, m).first;
            g.edgeVM = findEdge(fGrid, v, m).first;
            g.rmu = rForParent(m, u);
            g.rmv = rForParent(m, v);
            const std::array<int32_t, 2> tris{ce.triA, ce.triB};
            for (int t = 0; t < 2; ++t) {
                const auto& tri = cGrid.triangles[size_t(tris[t])];
                int32_t w = -1;
                for (int32_t vert : tri.v)
                    if (vert != u && vert != v) w = vert;
                assert(w >= 0);
                const int32_t mUW = coarseEdgeMid[size_t(findEdge(cGrid, u, w).first)];
                const int32_t mVW = coarseEdgeMid[size_t(findEdge(cGrid, v, w).first)];
                auto& wing = g.wing[t];
                std::tie(wing.edgeUW_VW, wing.flipUW_VW) = findEdge(fGrid, mUW, mVW);
                std::tie(wing.edgeUW_M, wing.flipUW_M) = findEdge(fGrid, mUW, m);
                std::tie(wing.edgeM_VW, wing.flipM_VW) = findEdge(fGrid, m, mVW);
                wing.rUW_u = rForParent(mUW, u);
                wing.rVW_v = rForParent(mVW, v);
            }
        }
    }
    return mg;
}

void setupLidMultigrid(const LidMultigridHierarchy& mg,
                       std::span<const Block2x2> fineDiag,
                       std::span<const Block2x2> fineEdges,
                       LidMultigridWorkspace& ws, Workers* workers) {
    ws.ensure(mg);
    const int L = mg.topLevel();
    for (int l = L - 1; l >= 0; --l) {
        const IcoGrid& cGrid = mg.gridAt(l);
        const auto& tr = mg.transitions[size_t(l)];
        const auto fDiag = (l + 1 == L) ? fineDiag : std::span<const Block2x2>(ws.levels[size_t(l + 1)].diag);
        const auto fEdges = (l + 1 == L) ? fineEdges : std::span<const Block2x2>(ws.levels[size_t(l + 1)].edges);
        auto& cData = ws.levels[size_t(l)];
        Workers* lvlWorkers = cGrid.cells >= MgParallelCells ? workers : nullptr;

        forLidBlocks(cGrid.cells, lvlWorkers, [&](int, int first, int last) {
            for (int u = first; u < last; ++u) {
                Block2x2 diag = fDiag[size_t(u)];
                const auto& g = tr.vertexGather[size_t(u)];
                for (int k = 0; k < g.deg; ++k) {
                    const Block2x2& Rk = g.rmu[k];
                    diag.add(mulBlockTL(Rk, mulBlock(fDiag[size_t(g.midFine[k])], Rk)));
                    diag.addSym(mulBlock(fEdges[size_t(g.edgeUM[k])], Rk));
                    const int kNext = (k + 1 == g.deg) ? 0 : k + 1;
                    const Block2x2 Kmm = fetchEdge(fEdges, g.edgeMM[k], g.mmFlip[k]);
                    diag.addSym(mulBlockTL(Rk, mulBlock(Kmm, g.rmu[kNext])));
                }
                const double symOff = 0.5 * (diag.xy + diag.yx);
                diag.xy = diag.yx = symOff;
                cData.diag[size_t(u)] = diag;
            }
        });

        forLidBlocks(int(cGrid.edges.size()), lvlWorkers, [&](int, int first, int last) {
            for (int e = first; e < last; ++e) {
                const auto& g = tr.edgeGather[size_t(e)];
                Block2x2 off = mulBlockTL(g.rmu, mulBlock(fDiag[size_t(g.midFine)], g.rmv));
                off.add(mulBlock(fEdges[size_t(g.edgeUM)], g.rmv));
                off.add(mulBlockTL(g.rmu, transposeBlock(fEdges[size_t(g.edgeVM)])));
                for (int t = 0; t < 2; ++t) {
                    const auto& wing = g.wing[t];
                    const Block2x2 K12 = fetchEdge(fEdges, wing.edgeUW_VW, wing.flipUW_VW);
                    const Block2x2 K1m = fetchEdge(fEdges, wing.edgeUW_M, wing.flipUW_M);
                    const Block2x2 Km2 = fetchEdge(fEdges, wing.edgeM_VW, wing.flipM_VW);
                    off.add(mulBlockTL(wing.rUW_u, mulBlock(K12, wing.rVW_v)));
                    off.add(mulBlockTL(wing.rUW_u, mulBlock(K1m, g.rmv)));
                    off.add(mulBlockTL(g.rmu, mulBlock(Km2, wing.rVW_v)));
                }
                cData.edges[size_t(e)] = off;
            }
        });
        // Convert exact double Galerkin coarse level to 112 B float32 LidRowF32 + 16 B invDiag for fast V-cycle SpMV.
        if (l >= 1) buildLidRowsF32(cGrid, cData.diag, cData.edges, cData.rows, cData.invDiag, lvlWorkers);
    }
    const auto l0Diag = (L == 0) ? fineDiag : std::span<const Block2x2>(ws.levels[0].diag);
    const auto l0Edges = (L == 0) ? fineEdges : std::span<const Block2x2>(ws.levels[0].edges);
    factorL0Cholesky(mg.gridAt(0), l0Diag, l0Edges, ws.l0Factor, ws.l0Factored);
}

double applyLidMultigridVcycle(const LidMultigridHierarchy& mg,
                               std::span<const LidRowF32> fineRows,
                               std::span<const ColBlock2x2F32> fineInvDiag,
                               LidMultigridWorkspace& ws,
                               std::span<const TangentVector> rhs,
                               std::span<TangentVector> out,
                               Workers* workers,
                               bool finePreStep1Ready) {
    const int L = mg.topLevel();
    if (L == 0) {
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
        return acc;
    }

    // Downward leg: L -> 1 (all arithmetic in float32 using 112 B LidRowF32 + 16 B invDiag).
    // Fuses restriction r_c = P^T r_f into next-level pre-smooth step 1 (cTmp = omega1 * D_c^-1 r_c).
    for (int l = L; l >= 1; --l) {
        const IcoGrid& g = mg.gridAt(l);
        const auto rows = (l == L) ? fineRows : std::span<const LidRowF32>(ws.levels[size_t(l)].rows);
        const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
        const auto& nbr = mg.levelNbr[size_t(l)];
        auto& b = ws.levels[size_t(l)].b;
        auto& u = ws.levels[size_t(l)].u;
        auto& tmp = ws.levels[size_t(l)].tmp;
        auto& res = ws.levels[size_t(l)].res;
        Workers* lvlWorkers = g.cells >= MgParallelCells ? workers : nullptr;

        if (l == L && !finePreStep1Ready) {
            // Convert double rhs -> float b once and fuse pre-smooth step 1 from u = 0 into tmp.
            forLidBlocks(g.cells, lvlWorkers, [&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const TangentVectorF32 bi{float(rhs[size_t(i)].x), float(rhs[size_t(i)].y)};
                    b[size_t(i)] = bi;
                    tmp[size_t(i)] = invDiag[size_t(i)].apply(bi) * ChebOmega1;
                }
            });
        }
        spmvSmoothStepF32(g, rows, invDiag, nbr, b, tmp, u, ChebOmega2, lvlWorkers);
        spmvResidualF32(g, rows, nbr, b, u, res, lvlWorkers);

        // Restrict r_c = P^T r_f (streams compact 124 B MgVertexRestrictF32).
        // For coarse levels >= 1, fuse pre-smooth step 1 (cTmp = omega1 * cInvDiag * cb) into the same sweep.
        const IcoGrid& cGrid = mg.gridAt(l - 1);
        const auto& tr = mg.transitions[size_t(l - 1)];
        auto& cb = ws.levels[size_t(l - 1)].b;
        Workers* cWorkers = cGrid.cells >= MgParallelCells ? workers : nullptr;
        if (l - 1 >= 1) {
            auto& cTmp = ws.levels[size_t(l - 1)].tmp;
            const auto& cInvDiag = ws.levels[size_t(l - 1)].invDiag;
            forLidBlocks(cGrid.cells, cWorkers, [&](int, int first, int last) {
                for (int c = first; c < last; ++c) {
                    TangentVectorF32 sum = res[size_t(c)];
                    const auto& rf = tr.restrictF32[size_t(c)];
                    for (int k = 0; k < rf.deg; ++k) sum = sum + rf.rmuTF32[k].apply(res[size_t(rf.midFine[k])]);
                    cb[size_t(c)] = sum;
                    cTmp[size_t(c)] = cInvDiag[size_t(c)].apply(sum) * ChebOmega1;
                }
            });
        } else {
            forLidBlocks(cGrid.cells, cWorkers, [&](int, int first, int last) {
                for (int c = first; c < last; ++c) {
                    TangentVectorF32 sum = res[size_t(c)];
                    const auto& rf = tr.restrictF32[size_t(c)];
                    for (int k = 0; k < rf.deg; ++k) sum = sum + rf.rmuTF32[k].apply(res[size_t(rf.midFine[k])]);
                    cb[size_t(c)] = sum;
                }
            });
        }
    }

    // Bottom solve at L0 (exact double 24x24 Cholesky)
    if (ws.l0Factored) {
        solveL0Cholesky(ws.l0Factor, std::span<const TangentVectorF32>(ws.levels[0].b),
                        std::span<TangentVectorF32>(ws.levels[0].u));
    } else {
        for (int i = 0; i < 12; ++i) {
            const ColBlock2x2F32 inv0 = invertBlockToColF32(ws.levels[0].diag[size_t(i)]);
            ws.levels[0].u[size_t(i)] = inv0.apply(ws.levels[0].b[size_t(i)]);
        }
    }

    // Upward leg: 1 -> L
    for (int l = 1; l <= L; ++l) {
        const IcoGrid& g = mg.gridAt(l);
        const IcoGrid& cGrid = mg.gridAt(l - 1);
        const auto& tr = mg.transitions[size_t(l - 1)];
        const auto rows = (l == L) ? fineRows : std::span<const LidRowF32>(ws.levels[size_t(l)].rows);
        const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
        const auto& nbr = mg.levelNbr[size_t(l)];
        const auto& b = ws.levels[size_t(l)].b;
        auto& u = ws.levels[size_t(l)].u;
        const auto& cu = ws.levels[size_t(l - 1)].u;
        auto& tmp = ws.levels[size_t(l)].tmp;
        const int32_t coarseN = cGrid.cells;
        Workers* lvlWorkers = g.cells >= MgParallelCells ? workers : nullptr;

        // Prolongate u_f += P u_c (streams compact 40 B MgMidpointF32)
        forLidBlocks(g.cells, lvlWorkers, [&](int, int first, int last) {
            const int cEnd = std::min(last, int(coarseN));
            for (int i = first; i < cEnd; ++i) u[size_t(i)] = u[size_t(i)] + cu[size_t(i)];
            const int mStart = std::max(first, int(coarseN));
            for (int i = mStart; i < last; ++i) {
                const auto& mp = tr.prolongF32[size_t(i - coarseN)];
                u[size_t(i)] = u[size_t(i)] + mp.ruF32.apply(cu[size_t(mp.u)])
                             + mp.rvF32.apply(cu[size_t(mp.v)]);
            }
        });
        // Symmetric 2-step post-smooth: u -> tmp (omega2) -> u (omega1).
        // On the finest level L, write double out and fuse exact double dot(rhs, out).
        spmvSmoothStepF32(g, rows, invDiag, nbr, b, u, tmp, ChebOmega2, lvlWorkers);
        if (l == L) return spmvSmoothStepToDoubleDot(g, rows, invDiag, nbr, b, rhs, tmp, out, ChebOmega1, ws.blockDot, lvlWorkers);
        spmvSmoothStepF32(g, rows, invDiag, nbr, b, tmp, u, ChebOmega1, lvlWorkers);
    }
    return 0.0;
}

} // namespace derivean::sim
