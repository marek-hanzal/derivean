#include "ocean/fn/OceanInternal.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::ocean {
namespace {

struct IslandEdge {
    int32_t wetLocal{};
    double conductance{};
};

struct IslandRow {
    std::vector<IslandEdge> edges;
    double diag{};
    double rhs{};
};

struct BasinSystem {
    const grid::IcoGrid* grid{};
    const OceanWorkspace* ws{};
    std::span<const int32_t> wetCells;
    std::vector<int32_t> psiToLocal;
    std::vector<IslandRow> islands;
    std::vector<double> invDiag;
    bool pinZero{};

    static void applyStatic(const void* ctx, const std::vector<double>& x,
                            std::vector<double>& out, core::Workers* workers) {
        const auto& self = *static_cast<const BasinSystem*>(ctx);
        const int32_t nWet = int32_t(self.wetCells.size());
        auto evalWet = [&](int begin, int end) {
            for (int u = begin; u < end; ++u) {
                if (self.pinZero && u == 0) { out[0] = x[0]; continue; }
                const size_t ci = size_t(self.wetCells[size_t(u)]);
                const uint8_t deg = self.grid->degree[ci];
                double val = self.ws->gyreDiagonal[ci] * x[size_t(u)];
                const auto& gn = self.ws->gyreNeighbor[ci];
                const auto& pidx = self.ws->cells[ci].psiIdx;
                for (uint8_t k = 0; k < deg; ++k) {
                    const int32_t loc = self.psiToLocal[size_t(pidx[k])];
                    if (loc >= 0) val -= gn[k] * x[size_t(loc)];
                }
                out[size_t(u)] = val;
            }
        };
        if (workers && nWet >= 1024) workers->parallelFor(nWet, evalWet, 256);
        else evalWet(0, nWet);
        for (size_t m = 0; m < self.islands.size(); ++m) {
            const auto& row = self.islands[m];
            const size_t idx = size_t(nWet) + m;
            double val = row.diag * x[idx];
            for (const auto& e : row.edges) val -= e.conductance * x[size_t(e.wetLocal)];
            out[idx] = val;
        }
    }
};

void labelDryComponents(const grid::IcoGrid& grid, OceanWorkspace& ws) {
    const size_t n = size_t(grid.cells);
    ws.dryComp.assign(n, -1);
    ws.dryCompSize.clear();
    ws.dryCompCount = 0;
    for (int32_t start = 0; start < grid.cells; ++start) {
        if (ws.cells[size_t(start)].depth > 0.0 || ws.dryComp[size_t(start)] >= 0) continue;
        const int32_t comp = ws.dryCompCount++;
        ws.dryComp[size_t(start)] = comp;
        ws.frontier.clear();
        ws.frontier.push_back(start);
        for (size_t fi = 0; fi < ws.frontier.size(); ++fi) {
            const int32_t u = ws.frontier[fi];
            for (uint8_t k = 0; k < grid.degree[size_t(u)]; ++k) {
                const int32_t v = grid.neighbors[size_t(u)][k];
                if (ws.cells[size_t(v)].depth > 0.0 || ws.dryComp[size_t(v)] >= 0) continue;
                ws.dryComp[size_t(v)] = comp;
                ws.frontier.push_back(v);
            }
        }
        ws.dryCompSize.push_back(int32_t(ws.frontier.size()));
    }
}

} // namespace

void solveBasinGyres(const OceanSolveInput& input, OceanWorkspace& ws, double omega, double rStommel,
                     double rhoWater, core::Workers* workers) {
    const grid::IcoGrid& grid = input.grid;
    const size_t n = size_t(grid.cells);
    ws.gyreNeighbor.resize(n);
    ws.gyreDiagonal.assign(n, 0.0);
    labelDryComponents(grid, ws);

    // Solve each connected ocean basin independently (exact basin isolation + Godfrey 1989 island rule).
    ws.psi.assign(n + 1, 0.0);
    OceanSolveDiagnostics diag{};
    diag.basinCount = ws.basinCount;
    std::vector<int32_t> compToIsland(size_t(std::max(1, ws.dryCompCount)), -1);
    std::vector<int32_t> touchedComps;

    for (int32_t b = 0; b < ws.basinCount; ++b) {
        const auto& bWet = ws.basinWet[size_t(b)];
        if (bWet.empty()) continue;
        touchedComps.clear();
        bool hasSillBoundary = false;
        for (int32_t c : bWet) {
            for (uint8_t k = 0; k < grid.degree[size_t(c)]; ++k) {
                if (ws.cells[size_t(c)].across[k] != grid.cells) continue;
                const int32_t dc = ws.dryComp[size_t(grid.neighbors[size_t(c)][k])];
                if (dc < 0) { hasSillBoundary = true; continue; }
                if (compToIsland[size_t(dc)] == -1) { compToIsland[size_t(dc)] = -2; touchedComps.push_back(dc); }
            }
        }
        int32_t refComp = -1;
        if (!hasSillBoundary) {
            for (int32_t dc : touchedComps) {
                if (refComp < 0 || ws.dryCompSize[size_t(dc)] > ws.dryCompSize[size_t(refComp)] ||
                    (ws.dryCompSize[size_t(dc)] == ws.dryCompSize[size_t(refComp)] && dc < refComp))
                    refComp = dc;
            }
        }
        int32_t nIslands = 0;
        for (int32_t dc : touchedComps) compToIsland[size_t(dc)] = (dc == refComp) ? -1 : nIslands++;
        const int32_t islandBaseSlot = int32_t(ws.psi.size());
        ws.psi.resize(ws.psi.size() + size_t(nIslands), 0.0);
        diag.islandCount += nIslands;

        BasinSystem sys{&grid, &ws, bWet, {}, {}, {}, !hasSillBoundary && touchedComps.empty()};
        sys.psiToLocal.assign(ws.psi.size(), -1);
        for (size_t u = 0; u < bWet.size(); ++u) sys.psiToLocal[size_t(bWet[u])] = int32_t(u);
        for (int32_t m = 0; m < nIslands; ++m)
            sys.psiToLocal[size_t(islandBaseSlot + m)] = int32_t(bWet.size()) + m;
        sys.islands.resize(size_t(nIslands));

        double wetDiagSum = 0.0;
        for (size_t u = 0; u < bWet.size(); ++u) {
            const int32_t c = bWet[u];
            const size_t ci = size_t(c);
            const double beta = 2.0 * omega * ws.cosLatV[ci] / geometry::PlanetRadius;
            const double invA = 1.0 / grid.area[ci];
            double d = 0.0;
            for (uint8_t k = 0; k < grid.degree[ci]; ++k) {
                const auto& face = grid.edges[size_t(grid.cellEdges[ci][k])];
                const geometry::Vec3 nOut = face.normal * (face.left == c ? 1.0 : -1.0);
                // Patankar (1980) Eq. 5.39 Peclet-limited hybrid scheme: zero numerical diffusion for Pe <= 2.
                const double aEdge = rStommel * invA * face.weight;
                const double bEdge = beta * dot(nOut, ws.eastDir[ci]) * face.length * invA;
                if (aEdge > 1.0e-30) diag.maxPeclet = std::max(diag.maxPeclet, std::abs(bEdge) / aEdge);
                const double w = std::max(aEdge + 0.5 * bEdge, std::max(0.0, bEdge));
                ws.gyreNeighbor[ci][k] = w;
                d += w;
                if (ws.cells[ci].across[k] != grid.cells) {
                    ws.cells[ci].psiIdx[k] = ws.cells[ci].across[k];
                } else {
                    const int32_t dc = ws.dryComp[size_t(grid.neighbors[ci][k])];
                    const int32_t isl = dc >= 0 ? compToIsland[size_t(dc)] : -1;
                    if (isl >= 0) {
                        ws.cells[ci].psiIdx[k] = islandBaseSlot + isl;
                        // Godfrey (1989) Eq. 5 island circulation integral closure.
                        auto& row = sys.islands[size_t(isl)];
                        const double cond = rStommel * face.weight;
                        row.edges.push_back({int32_t(u), cond});
                        row.diag += cond;
                        row.rhs += (dot(ws.tau[ci], cross(grid.centre[ci], nOut)) / (rhoWater * ThermoclineDepth)) * face.length;
                    } else {
                        ws.cells[ci].psiIdx[k] = grid.cells;
                    }
                }
            }
            ws.gyreDiagonal[ci] = d;
            wetDiagSum += d;
        }
        const double meanWetDiag = wetDiagSum / std::max(1.0, double(bWet.size()));
        for (auto& row : sys.islands) {
            const double scale = row.diag > 1.0e-30 ? (meanWetDiag / row.diag) : 1.0;
            row.diag *= scale;
            row.rhs *= scale;
            for (auto& e : row.edges) e.conductance *= scale;
        }

        const size_t dim = bWet.size() + size_t(nIslands);
        sys.invDiag.resize(dim, 1.0);
        std::vector<double> rhs(dim, 0.0);
        for (size_t u = 0; u < bWet.size(); ++u) {
            const size_t ci = size_t(bWet[u]);
            if (sys.pinZero && u == 0) { sys.invDiag[0] = 1.0; rhs[0] = 0.0; continue; }
            sys.invDiag[u] = ws.gyreDiagonal[ci] > 1.0e-30 ? (1.0 / ws.gyreDiagonal[ci]) : 1.0;
            rhs[u] = -ws.curlRhs[ci];
        }
        for (size_t m = 0; m < sys.islands.size(); ++m) {
            const size_t idx = bWet.size() + m;
            sys.invDiag[idx] = sys.islands[m].diag > 1.0e-30 ? (1.0 / sys.islands[m].diag) : 1.0;
            rhs[idx] = sys.islands[m].rhs;
        }

        std::vector<double> sol;
        const OceanLinearOp op{int32_t(dim), &sys.invDiag, &BasinSystem::applyStatic, &sys};
        const OceanBiCGSTABResult st = solveOceanBiCGSTAB(op, rhs, sol, workers);
        diag.gyreConverged = diag.gyreConverged && st.converged;
        diag.gyreIterations = std::max(diag.gyreIterations, st.iterations);
        diag.gyreRelativeResidual = std::max(diag.gyreRelativeResidual, st.relResidual);
        for (size_t u = 0; u < bWet.size(); ++u) ws.psi[size_t(bWet[u])] = sol[u];
        for (int32_t m = 0; m < nIslands; ++m) ws.psi[size_t(islandBaseSlot + m)] = sol[bWet.size() + size_t(m)];
        for (int32_t dc : touchedComps) compToIsland[size_t(dc)] = -1;
    }
    input.ocean.diagnostics = diag;
}

} // namespace derivean::ocean
