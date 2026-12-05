// Nested icosahedral multigrid hierarchy construction, rigid-rotation-exact tangent transfer
// operators, and padded AoSoA-4 neighbor tables. Brandt (1977), Trottenberg et al. (2001).
#include "rheology/fn/LidMultigrid.hpp"

#include "grid/fn/IcoGrid.hpp"

#include <cassert>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace derivean::rheology {
namespace {

Block2x2 frameTransfer(const TangentFrame& dst, const TangentFrame& src, double scale) {
    return {dot(dst.x, src.x) * scale, dot(dst.x, src.y) * scale,
            dot(dst.y, src.x) * scale, dot(dst.y, src.y) * scale};
}

std::pair<int32_t, uint8_t> findEdge(const grid::IcoGrid& grid, int32_t a, int32_t b) {
    for (int k = 0; k < grid.degree[a]; ++k) {
        if (grid.neighbors[a][k] == b) {
            return {grid.cellEdges[a][k], uint8_t(a > b ? 1 : 0)};
        }
    }
    throw std::logic_error("lid multigrid expected nested edge not found");
}

std::vector<std::array<int32_t, 6>> buildNbrTable(const grid::IcoGrid& g) {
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
        const grid::IcoGrid& g = mg.gridAt(int(l));
        auto& ld = levels[l];
        const size_t n = size_t(g.cells);
        const size_t paddedN = (n + 3u) & ~size_t(3u);
        const size_t e = g.edges.size();
        if (l + 1 < numLevels) {
            if (ld.diag.size() != n) ld.diag.resize(n);
            if (ld.edges.size() != e) ld.edges.resize(e);
            if (l >= 1) {
                const size_t groups = paddedN >> 2;
                if (ld.rows4.size() != groups) ld.rows4.resize(groups);
                if (ld.invDiag.size() != n) ld.invDiag.resize(n);
            }
        }
        if (ld.u.size() != paddedN) ld.u.assign(paddedN, TangentVectorF32{});
        if (ld.b.size() != paddedN) ld.b.assign(paddedN, TangentVectorF32{});
        if (ld.tmp.size() != paddedN) ld.tmp.assign(paddedN, TangentVectorF32{});
        if (ld.res.size() != paddedN) ld.res.assign(paddedN, TangentVectorF32{});
    }
    const size_t fineBlocks = size_t(lidBlockCount(mg.gridAt(mg.topLevel()).cells));
    if (blockDot.size() != fineBlocks) blockDot.assign(fineBlocks, 0.0);
}

LidMultigridHierarchy buildLidMultigridHierarchy(const grid::IcoGrid& fineGrid, std::span<const TangentFrame> frames) {
    LidMultigridHierarchy mg;
    mg.fineGrid = &fineGrid;
    const int L = fineGrid.level;
    mg.coarseGrids.reserve(size_t(L));
    for (int l = 0; l < L; ++l) mg.coarseGrids.push_back(grid::makeIcoGrid(l));
    mg.transitions.resize(size_t(L));
    mg.levelNbr.resize(size_t(L) + 1);
    mg.levelNbr4.resize(size_t(L) + 1);
    for (int l = 0; l <= L; ++l) {
        mg.levelNbr[size_t(l)] = buildNbrTable(mg.gridAt(l));
        mg.levelNbr4[size_t(l)] = buildNbr4Table(mg.levelNbr[size_t(l)]);
    }
    if (L <= 0) return mg;

    for (int l = 0; l < L; ++l) {
        const grid::IcoGrid& cGrid = mg.gridAt(l);
        const grid::IcoGrid& fGrid = mg.gridAt(l + 1);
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

} // namespace derivean::rheology
