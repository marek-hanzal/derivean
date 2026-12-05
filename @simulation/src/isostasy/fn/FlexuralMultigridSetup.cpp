#include "isostasy/fn/FlexuralMultigrid.hpp"

#include "core/service/Workers.hpp"
#include "grid/fn/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::isostasy {
namespace {

constexpr int BaseMgLevel = 2;

void initLevelTopology(FlexMgLevel& lv, const std::shared_ptr<const grid::IcoGrid>& g) {
    lv.grid = g;
    const int n = g->cells;
    lv.nbrs.resize(size_t(n));
    lv.baseWeights.resize(size_t(n));
    lv.weights.resize(size_t(n));
    lv.invArea.resize(size_t(n));
    for (int i = 0; i < n; ++i) {
        lv.invArea[size_t(i)] = 1.0 / g->area[size_t(i)];
        lv.nbrs[size_t(i)].fill(i);
        lv.baseWeights[size_t(i)].fill(0.0);
        for (int k = 0; k < g->degree[size_t(i)]; ++k) {
            lv.nbrs[size_t(i)][size_t(k)] = g->neighbors[size_t(i)][size_t(k)];
            lv.baseWeights[size_t(i)][size_t(k)] = g->edges[size_t(g->cellEdges[size_t(i)][size_t(k)])].weight;
        }
    }
    lv.kNorm.resize(size_t(n));
    lv.rigidity.resize(size_t(n));
    lv.invDiag.resize(size_t(n));
    lv.u.resize(size_t(n));
    lv.rhs.resize(size_t(n));
    lv.res.resize(size_t(n));
    lv.tmp.resize(size_t(n));
    lv.ap.resize(size_t(n));
    lv.z.resize(size_t(n));
    lv.p.resize(size_t(n));
    lv.broken.resize(g->edges.size(), 0);
}

void buildTransferMaps(FlexMgLevel& fine, const FlexMgLevel& coarse) {
    const auto& fg = *fine.grid;
    const auto& cg = *coarse.grid;
    const int nc = cg.cells, nf = fg.cells;
    fine.midParents.assign(size_t(nf - nc), {0, 0});
    fine.coarseChildMids.assign(size_t(nc), {0, 0, 0, 0, 0, 0});
    fine.coarseEdgeChildren.assign(cg.edges.size(), {0, 0});

    for (int v = nc; v < nf; ++v) {
        int32_t p[2] = {-1, -1}, fEdge[2] = {0, 0};
        int found = 0;
        for (int k = 0; k < fg.degree[size_t(v)]; ++k) {
            const int32_t nb = fg.neighbors[size_t(v)][size_t(k)];
            if (nb < nc && found < 2) {
                p[found] = nb;
                fEdge[found] = fg.cellEdges[size_t(v)][size_t(k)];
                ++found;
            }
        }
        fine.midParents[size_t(v - nc)] = {p[0], p[1]};
        for (int s = 0; s < 2; ++s) {
            const int32_t c0 = p[s], c1 = p[1 - s];
            for (int k = 0; k < cg.degree[size_t(c0)]; ++k) {
                if (cg.neighbors[size_t(c0)][size_t(k)] == c1) {
                    fine.coarseChildMids[size_t(c0)][size_t(k)] = v;
                    if (s == 0) fine.coarseEdgeChildren[size_t(cg.cellEdges[size_t(c0)][size_t(k)])] = {fEdge[0], fEdge[1]};
                    break;
                }
            }
        }
    }
}

} // namespace

std::shared_ptr<FlexMultigridHierarchy> ensureFlexMultigrid(const grid::IcoGrid& fineGrid,
                                                            std::shared_ptr<FlexMultigridHierarchy>& cache) {
    if (fineGrid.level <= BaseMgLevel) return nullptr;
    if (cache && cache->fineLevel == fineGrid.level) return cache;
    auto mg = std::make_shared<FlexMultigridHierarchy>();
    mg->fineLevel = fineGrid.level;
    for (int l = fineGrid.level; l >= BaseMgLevel; --l) {
        FlexMgLevel lv{};
        initLevelTopology(lv, std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(l)));
        mg->levels.push_back(std::move(lv));
    }
    for (size_t i = 0; i + 1 < mg->levels.size(); ++i) buildTransferMaps(mg->levels[i], mg->levels[i + 1]);
    cache = mg;
    return cache;
}

void prepareFlexMultigridOperators(FlexMultigridHierarchy& mg, std::span<const double> fineK,
                                   std::span<const double> fineRig, std::span<const double> fineInvDiag,
                                   std::span<const uint8_t> fineBroken, bool anyBroken, core::Workers* workers) {
    auto& f0 = mg.levels[0];
    const size_t n0 = size_t(f0.grid->cells);
    std::copy_n(fineK.data(), n0, f0.kNorm.data());
    std::copy_n(fineRig.data(), n0, f0.rigidity.data());
    std::copy_n(fineInvDiag.data(), n0, f0.invDiag.data());
    f0.useBroken = anyBroken && fineBroken.size() == f0.grid->edges.size();
    if (f0.useBroken) {
        std::copy_n(fineBroken.data(), fineBroken.size(), f0.broken.data());
        for (int i = 0; i < f0.grid->cells; ++i) {
            f0.weights[size_t(i)] = f0.baseWeights[size_t(i)];
            for (int k = 0; k < f0.grid->degree[size_t(i)]; ++k)
                if (f0.broken[size_t(f0.grid->cellEdges[size_t(i)][size_t(k)])]) f0.weights[size_t(i)][size_t(k)] = 0.0;
        }
    }
    for (size_t idx = 0; idx + 1 < mg.levels.size(); ++idx) {
        const auto& fl = mg.levels[idx];
        auto& cl = mg.levels[idx + 1];
        const int nc = cl.grid->cells;
        const auto& fArea = fl.grid->area;
        cl.useBroken = fl.useBroken;
        if (cl.useBroken) {
            for (size_t e = 0; e < cl.grid->edges.size(); ++e) {
                const auto [e0, e1] = fl.coarseEdgeChildren[e];
                cl.broken[e] = (fl.broken[size_t(e0)] || fl.broken[size_t(e1)]) ? 1 : 0;
            }
        }
        auto coarsen = [&](int b, int e) {
            for (int i = b; i < e; ++i) {
                const size_t ui = size_t(i);
                double wSum = fArea[ui], kAcc = fArea[ui] * fl.kNorm[ui], rAcc = fArea[ui] * fl.rigidity[ui];
                const auto& mids = fl.coarseChildMids[ui];
                for (int k = 0; k < cl.grid->degree[ui]; ++k) {
                    const size_t mv = size_t(mids[size_t(k)]);
                    const double w = 0.5 * fArea[mv];
                    wSum += w; kAcc += w * fl.kNorm[mv]; rAcc += w * fl.rigidity[mv];
                }
                cl.kNorm[ui] = kAcc / wSum;
                bool edgeBroken = false;
                if (cl.useBroken) {
                    cl.weights[ui] = cl.baseWeights[ui];
                    for (int k = 0; k < cl.grid->degree[ui]; ++k) {
                        if (cl.broken[size_t(cl.grid->cellEdges[ui][size_t(k)])]) {
                            cl.weights[ui][size_t(k)] = 0.0;
                            edgeBroken = true;
                        }
                    }
                }
                cl.rigidity[ui] = edgeBroken ? 0.0 : (rAcc / wSum);
            }
        };
        if (workers && nc >= 2048) workers->parallelFor(nc, coarsen, 256); else coarsen(0, nc);

        const auto& cw = cl.useBroken ? cl.weights : cl.baseWeights;
        for (int i = 0; i < nc; ++i) {
            const size_t ui = size_t(i);
            double sumW = 0.0, nbrDiag = 0.0;
            for (int k = 0; k < cl.grid->degree[ui]; ++k) {
                const double wk = cw[ui][size_t(k)];
                if (wk == 0.0) continue;
                sumW += wk;
                const size_t j = size_t(cl.grid->neighbors[ui][size_t(k)]);
                nbrDiag += cl.rigidity[j] * (wk * cl.invArea[j]) * wk;
            }
            const double selfTerm = sumW * cl.invArea[ui];
            const double diag = cl.kNorm[ui] + cl.rigidity[ui] * selfTerm * selfTerm + nbrDiag * cl.invArea[ui];
            cl.invDiag[ui] = 1.0 / std::max(cl.kNorm[ui], diag);
        }
    }
}

} // namespace derivean::isostasy
