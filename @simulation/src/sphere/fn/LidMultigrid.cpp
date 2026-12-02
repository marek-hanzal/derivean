// Mixed-precision geometric multigrid V-cycle preconditioner on the nested icosahedral hierarchy
// (674 lines): exact double Galerkin coarsening A_c = P^T A_f P and L0 (24x24) Cholesky preserve
// basal drag M even at K/M > 1e7 (cold planets, Tp <= 1050 K), while the persistent-team V-cycle
// streams AoSoA-4 float32 LidRow4F32 + invDiag with hybrid nu(L6)=1 smoothing. Brandt (1977), Trottenberg et al. (2001).
#include "sphere/fn/LidMultigrid.hpp"

#include "sphere/fn/IcoGrid.hpp"

#include <cassert>
#include <cmath>
#include <stdexcept>

namespace derivean::sim {
namespace {

// Inside a persistent team (sub-microsecond barriers), L4 (2562 cells), L5 (10242) and L6 (40962)
// all parallelize cleanly; L3..L0 (<= 642 cells) execute serially on tid=0 with zero barriers.
constexpr int MgTeamParallelCells = 2048;
constexpr int MgSetupParallelCells = 4096;
constexpr int MgSetupParallelEdges = 4096;

// Optimal 2-step Chebyshev polynomial smoother weights on [0.35, 3.05].
// Every P1 element stiffness K_T >= 0 couples 3 vertices, so Cauchy-Schwarz guarantees
// lambda_max(D^-1 A) <= 3.0 unconditionally on the fine grid and every Galerkin coarse grid.
// With omega1, omega2 in symmetric order pre/post, M_V^-1 is strictly SPD.
constexpr float ChebLambda1 = float(1.70 + 1.35 * 0.70710678118654752440);
constexpr float ChebLambda2 = float(1.70 - 1.35 * 0.70710678118654752440);
constexpr float ChebOmega1 = LidChebOmega1;
constexpr float ChebOmega2 = 1.0f / ChebLambda2;

inline Block2x2 colToBlock(const ColBlock2x2& c) {
    return {c.c0x, c.c1x, c.c0y, c.c1y};
}

void spmvSmoothStepF32Range(int first, int last, const LidRow4F32* __restrict rows4,
                            const ColBlock2x2F32* __restrict invPtr,
                            const LidNbr4* __restrict nbr4,
                            const TangentVectorF32* __restrict bPtr,
                            const TangentVectorF32* __restrict uPtr,
                            TangentVectorF32* __restrict outPtr, float omega) {
    for (int i = first; i < last; i += 4) {
        const int g = i >> 2;
        TangentVectorF32 vals[4];
        applyLidRow4F32(rows4[g], nbr4[g], uPtr, i, vals);
        const int rem = std::min(4, last - i);
        for (int r = 0; r < rem; ++r) {
            const int idx = i + r;
            outPtr[idx] = uPtr[idx] + invPtr[idx].apply(bPtr[idx] - vals[r]) * omega;
        }
    }
}

double spmvSmoothStepToDoubleDotRange(int first, int last, const LidRow4F32* __restrict rows4,
                                      const ColBlock2x2F32* __restrict invPtr,
                                      const LidNbr4* __restrict nbr4,
                                      const TangentVectorF32* __restrict bPtr,
                                      const TangentVector* __restrict rhsPtr,
                                      const TangentVectorF32* __restrict uPtr,
                                      TangentVector* __restrict outPtr, float omega) {
    double acc = 0.0;
    for (int i = first; i < last; i += 4) {
        const int g = i >> 2;
        TangentVectorF32 vals[4];
        applyLidRow4F32(rows4[g], nbr4[g], uPtr, i, vals);
        const int rem = std::min(4, last - i);
        for (int r = 0; r < rem; ++r) {
            const int idx = i + r;
            const TangentVectorF32 ui = uPtr[idx] + invPtr[idx].apply(bPtr[idx] - vals[r]) * omega;
            const TangentVector outVal{double(ui.x), double(ui.y)};
            outPtr[idx] = outVal;
            acc += dot(rhsPtr[idx], outVal);
        }
    }
    return acc;
}

void spmvResidualF32Range(int first, int last, const LidRow4F32* __restrict rows4,
                          const LidNbr4* __restrict nbr4,
                          const TangentVectorF32* __restrict bPtr,
                          const TangentVectorF32* __restrict uPtr,
                          TangentVectorF32* __restrict resPtr) {
    for (int i = first; i < last; i += 4) {
        const int g = i >> 2;
        TangentVectorF32 vals[4];
        applyLidRow4F32(rows4[g], nbr4[g], uPtr, i, vals);
        const int rem = std::min(4, last - i);
        for (int r = 0; r < rem; ++r) {
            const int idx = i + r;
            resPtr[idx] = bPtr[idx] - vals[r];
        }
    }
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

std::vector<LidNbr4> buildNbr4Table(const std::vector<std::array<int32_t, 6>>& nbr) {
    const size_t n = nbr.size();
    const size_t groups = (n + 3) / 4;
    std::vector<LidNbr4> nbr4(groups);
    for (size_t g = 0; g < groups; ++g) {
        for (int r = 0; r < 4; ++r) {
            const size_t idx = g * 4 + size_t(r);
            for (int k = 0; k < 6; ++k)
                nbr4[g].idx[k][r] = idx < n ? nbr[idx][size_t(k)] : 0;
        }
    }
    return nbr4;
}

} // namespace

void LidMultigridWorkspace::ensure(const LidMultigridHierarchy& mg) {
    const size_t numLevels = size_t(mg.topLevel()) + 1;
    if (levels.size() != numLevels) levels.resize(numLevels);
    for (size_t l = 0; l < numLevels; ++l) {
        const IcoGrid& g = mg.gridAt(int(l));
        auto& ld = levels[l];
        const size_t n = size_t(g.cells);
        const size_t paddedN = (n + 3u) & ~size_t(3u);
        const size_t e = g.edges.size();
        if (l + 1 < numLevels) {
            if (ld.diag.size() != n) ld.diag.resize(n);
            if (ld.edges.size() != e) ld.edges.resize(e);
        }
        if (ld.u.size() != paddedN) ld.u.assign(paddedN, TangentVectorF32{});
        if (ld.b.size() != paddedN) ld.b.assign(paddedN, TangentVectorF32{});
        if (ld.tmp.size() != paddedN) ld.tmp.assign(paddedN, TangentVectorF32{});
        if (ld.res.size() != paddedN) ld.res.assign(paddedN, TangentVectorF32{});
    }
    const size_t fineBlocks = size_t(lidBlockCount(mg.gridAt(mg.topLevel()).cells));
    if (blockDot.size() != fineBlocks) blockDot.assign(fineBlocks, 0.0);
}

LidMultigridHierarchy buildLidMultigridHierarchy(const IcoGrid& fineGrid, std::span<const TangentFrame> frames) {
    LidMultigridHierarchy mg;
    mg.fineGrid = &fineGrid;
    const int L = fineGrid.level;
    mg.coarseGrids.reserve(size_t(L));
    for (int l = 0; l < L; ++l) mg.coarseGrids.push_back(makeIcoGrid(l));
    mg.transitions.resize(size_t(L));
    mg.levelNbr.resize(size_t(L) + 1);
    mg.levelNbr4.resize(size_t(L) + 1);
    for (int l = 0; l <= L; ++l) {
        mg.levelNbr[size_t(l)] = buildNbrTable(mg.gridAt(l));
        mg.levelNbr4[size_t(l)] = buildNbr4Table(mg.levelNbr[size_t(l)]);
    }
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
                       std::span<const LidRow> fineRows,
                       std::span<const Block2x2> fineEdges,
                       LidMultigridWorkspace& ws, Workers* workers) {
    ws.ensure(mg);
    const int L = mg.topLevel();
    for (int l = L - 1; l >= 0; --l) {
        const IcoGrid& cGrid = mg.gridAt(l);
        const auto& tr = mg.transitions[size_t(l)];
        const bool fromFine = (l + 1 == L);
        const auto fDiag = fromFine ? std::span<const Block2x2>{} : std::span<const Block2x2>(ws.levels[size_t(l + 1)].diag);
        const auto fEdges = fromFine ? fineEdges : std::span<const Block2x2>(ws.levels[size_t(l + 1)].edges);
        const auto fetchDiag = [&](int32_t idx) -> Block2x2 {
            return fromFine ? colToBlock(fineRows[size_t(idx)].diag) : fDiag[size_t(idx)];
        };
        auto& cData = ws.levels[size_t(l)];
        Workers* cellWorkers = cGrid.cells >= MgSetupParallelCells ? workers : nullptr;
        Workers* edgeWorkers = int(cGrid.edges.size()) >= MgSetupParallelEdges ? workers : nullptr;

        forLidBlocks(cGrid.cells, cellWorkers, [&](int, int first, int last) {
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
                cData.diag[size_t(u)] = diag;
            }
        });

        // Factor common left-transpose factors (g.rmu^T and wing.rUW_u^T) to cut 15 -> 11 2x2 matmuls/edge.
        forLidBlocks(int(cGrid.edges.size()), edgeWorkers, [&](int, int first, int last) {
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
                cData.edges[size_t(e)] = off;
            }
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
                       LidMultigridWorkspace& ws, Workers* workers) {
    std::vector<LidRow> rows(fineDiag.size());
    for (size_t i = 0; i < fineDiag.size(); ++i) rows[i].diag = ColBlock2x2::fromNormal(fineDiag[i]);
    setupLidMultigrid(mg, rows, fineEdges, ws, workers);
}

void applyLidMultigridVcycleTeam(const LidMultigridHierarchy& mg,
                                 std::span<const LidRow4F32> fineRows4,
                                 std::span<const ColBlock2x2F32> fineInvDiag,
                                 LidMultigridWorkspace& ws,
                                 std::span<const TangentVector> rhs,
                                 std::span<TangentVector> out,
                                 int tid, int teamSize, Workers::TeamBarrier& barrier,
                                 double& outDot,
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
            outDot = acc;
        }
        barrier.sync(teamSize);
        return;
    }

    // Highest coarse level that runs serially on tid=0 (all levels <= serialTop execute
    // without barriers in one L1-resident burst).
    int serialTop = 0;
    for (int l = 1; l <= L; ++l) {
        if (mg.gridAt(l).cells < MgTeamParallelCells) serialTop = l;
    }

    auto restrictLevel = [&](int l, int first, int last) {
        const auto& tr = mg.transitions[size_t(l - 1)];
        const auto* __restrict resPtr = ws.levels[size_t(l)].res.data();
        auto* __restrict cbPtr = ws.levels[size_t(l - 1)].b.data();
        if (l - 1 >= 1) {
            auto* __restrict cTmpPtr = ws.levels[size_t(l - 1)].tmp.data();
            const auto* __restrict cInvPtr = ws.levels[size_t(l - 1)].invDiag.data();
            for (int c = first; c < last; ++c) {
                TangentVectorF32 sum = resPtr[c];
                const auto& rf = tr.restrictF32[size_t(c)];
                for (int k = 0; k < rf.deg; ++k) sum = sum + rf.rmuTF32[k].apply(resPtr[rf.midFine[k]]);
                cbPtr[c] = sum;
                cTmpPtr[c] = cInvPtr[c].apply(sum) * ChebOmega1;
            }
        } else {
            for (int c = first; c < last; ++c) {
                TangentVectorF32 sum = resPtr[c];
                const auto& rf = tr.restrictF32[size_t(c)];
                for (int k = 0; k < rf.deg; ++k) sum = sum + rf.rmuTF32[k].apply(resPtr[rf.midFine[k]]);
                cbPtr[c] = sum;
            }
        }
    };

    auto prolongLevel = [&](int l, int first, int last) {
        const int32_t coarseN = mg.gridAt(l - 1).cells;
        const auto& tr = mg.transitions[size_t(l - 1)];
        auto* __restrict uPtr = ws.levels[size_t(l)].u.data();
        const auto* __restrict cuPtr = ws.levels[size_t(l - 1)].u.data();
        const int cEnd = std::min(last, int(coarseN));
        for (int i = first; i < cEnd; ++i) uPtr[i] = uPtr[i] + cuPtr[i];
        const int mStart = std::max(first, int(coarseN));
        for (int i = mStart; i < last; ++i) {
            const auto& mp = tr.prolongF32[size_t(i - coarseN)];
            uPtr[i] = uPtr[i] + mp.ruF32.apply(cuPtr[mp.u]) + mp.rvF32.apply(cuPtr[mp.v]);
        }
    };

    // Downward parallel leg: L -> serialTop + 1.
    for (int l = L; l > serialTop; --l) {
        const IcoGrid& g = mg.gridAt(l);
        const auto rows4 = (l == L) ? fineRows4 : std::span<const LidRow4F32>(ws.levels[size_t(l)].rows4);
        const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
        const auto& nbr4 = mg.levelNbr4[size_t(l)];
        auto& b = ws.levels[size_t(l)].b;
        auto& u = ws.levels[size_t(l)].u;
        auto& tmp = ws.levels[size_t(l)].tmp;
        auto& res = ws.levels[size_t(l)].res;
        const bool singleSmooth = (l == L) && lidUseSingleFineSmooth(g.cells);

        if (l == L && !finePreStep1Ready) {
            auto* __restrict dst1 = singleSmooth ? u.data() : tmp.data();
            const float omega1 = singleSmooth ? LidSingleStepOmega : ChebOmega1;
            forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const TangentVectorF32 bi{float(rhs[size_t(i)].x), float(rhs[size_t(i)].y)};
                    b[size_t(i)] = bi;
                    dst1[i] = invDiag[size_t(i)].apply(bi) * omega1;
                }
            });
            barrier.sync(teamSize);
        }
        if (!singleSmooth) {
            forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
                spmvSmoothStepF32Range(first, last, rows4.data(), invDiag.data(), nbr4.data(),
                                       b.data(), tmp.data(), u.data(), ChebOmega2);
            });
            barrier.sync(teamSize);
        }
        forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
            spmvResidualF32Range(first, last, rows4.data(), nbr4.data(), b.data(), u.data(), res.data());
        });
        barrier.sync(teamSize);

        const IcoGrid& cGrid = mg.gridAt(l - 1);
        if (l - 1 > serialTop) {
            forLidBlocksTeam(cGrid.cells, tid, teamSize, [&](int, int first, int last) {
                restrictLevel(l, first, last);
            });
            barrier.sync(teamSize);
        } else if (tid == 0) {
            restrictLevel(l, 0, cGrid.cells);
        }
    }

    // Serial coarse V-cycle on tid=0: serialTop -> 0 -> serialTop (zero barriers).
    if (tid == 0) {
        for (int l = serialTop; l >= 1; --l) {
            const IcoGrid& g = mg.gridAt(l);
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
            restrictLevel(l, 0, mg.gridAt(l - 1).cells);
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
            const IcoGrid& g = mg.gridAt(l);
            const auto rows4 = (l == L) ? fineRows4 : std::span<const LidRow4F32>(ws.levels[size_t(l)].rows4);
            const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
            const auto& nbr4 = mg.levelNbr4[size_t(l)];
            const auto& b = ws.levels[size_t(l)].b;
            auto& u = ws.levels[size_t(l)].u;
            auto& tmp = ws.levels[size_t(l)].tmp;
            prolongLevel(l, 0, g.cells);
            spmvSmoothStepF32Range(0, g.cells, rows4.data(), invDiag.data(), nbr4.data(),
                                   b.data(), u.data(), tmp.data(), ChebOmega2);
            if (l == L) {
                outDot = spmvSmoothStepToDoubleDotRange(0, g.cells, rows4.data(), invDiag.data(), nbr4.data(),
                                                        b.data(), rhs.data(), tmp.data(), out.data(), ChebOmega1);
            } else {
                spmvSmoothStepF32Range(0, g.cells, rows4.data(), invDiag.data(), nbr4.data(),
                                       b.data(), tmp.data(), u.data(), ChebOmega1);
            }
        }
    }
    barrier.sync(teamSize);
    if (serialTop == L) return;

    // Upward parallel leg: serialTop + 1 -> L.
    for (int l = serialTop + 1; l <= L; ++l) {
        const IcoGrid& g = mg.gridAt(l);
        const auto rows4 = (l == L) ? fineRows4 : std::span<const LidRow4F32>(ws.levels[size_t(l)].rows4);
        const auto invDiag = (l == L) ? fineInvDiag : std::span<const ColBlock2x2F32>(ws.levels[size_t(l)].invDiag);
        const auto& nbr4 = mg.levelNbr4[size_t(l)];
        const auto& b = ws.levels[size_t(l)].b;
        auto& u = ws.levels[size_t(l)].u;
        auto& tmp = ws.levels[size_t(l)].tmp;
        const bool singleSmooth = (l == L) && lidUseSingleFineSmooth(g.cells);

        forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
            prolongLevel(l, first, last);
        });
        barrier.sync(teamSize);

        if (l == L) {
            if (!singleSmooth) {
                forLidBlocksTeam(g.cells, tid, teamSize, [&](int, int first, int last) {
                    spmvSmoothStepF32Range(first, last, rows4.data(), invDiag.data(), nbr4.data(),
                                           b.data(), u.data(), tmp.data(), ChebOmega2);
                });
                barrier.sync(teamSize);
            }
            const auto* __restrict postIn = singleSmooth ? u.data() : tmp.data();
            const float postOmega = singleSmooth ? LidSingleStepOmega : ChebOmega1;
            forLidBlocksTeam(g.cells, tid, teamSize, [&](int block, int first, int last) {
                ws.blockDot[size_t(block)] = spmvSmoothStepToDoubleDotRange(
                    first, last, rows4.data(), invDiag.data(), nbr4.data(),
                    b.data(), rhs.data(), postIn, out.data(), postOmega);
            });
            barrier.sync(teamSize);
            if (tid == 0) {
                double total = 0.0;
                const int blocks = lidBlockCount(g.cells);
                for (int block = 0; block < blocks; ++block) total += ws.blockDot[size_t(block)];
                outDot = total;
            }
            barrier.sync(teamSize);
            return;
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
}

double applyLidMultigridVcycle(const LidMultigridHierarchy& mg,
                               std::span<const LidRow4F32> fineRows4,
                               std::span<const ColBlock2x2F32> fineInvDiag,
                               LidMultigridWorkspace& ws,
                               std::span<const TangentVector> rhs,
                               std::span<TangentVector> out,
                               Workers* workers,
                               bool finePreStep1Ready) {
    double rz = 0.0;
    const int n = mg.gridAt(mg.topLevel()).cells;
    if (workers && n >= MgTeamParallelCells) {
        const int maxP = std::min(8, int(workers->threads()) + 1);
        workers->runTeam(maxP, [&](int tid, int teamSize, Workers::TeamBarrier& barrier) {
            applyLidMultigridVcycleTeam(mg, fineRows4, fineInvDiag, ws, rhs, out,
                                        tid, teamSize, barrier, rz, finePreStep1Ready);
        });
    } else {
        Workers::TeamBarrier local;
        applyLidMultigridVcycleTeam(mg, fineRows4, fineInvDiag, ws, rhs, out,
                                    0, 1, local, rz, finePreStep1Ready);
    }
    return rz;
}

} // namespace derivean::sim
