#include "ocean/fn/OceanInternal.hpp"

#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::ocean {
namespace {

constexpr double RefHemisphereAreaM2 = 4.2e13; // m², North Atlantic basin reference area (Rahmstorf 2002)
constexpr double BaroclinicDragLenM = 2.0e6;   // m, planetary baroclinic subpolar gyre length scale

void solveBasinPoissonPCG(const grid::IcoGrid& grid, OceanWorkspace& ws, const std::vector<int32_t>& bWet,
                          bool dirichletCoast, double dragInvL2, std::vector<double>& sol) {
    const size_t m = bWet.size();
    sol.assign(m, 0.0);
    auto& r = ws.pcgR; auto& z = ws.pcgZ; auto& p = ws.pcgP; auto& ap = ws.pcgAp; auto& invD = ws.pcgInvDiag;
    r.resize(m); z.resize(m); p.resize(m); ap.resize(m); invD.resize(m);
    double rhsNorm2 = 0.0;
    for (size_t li = 0; li < m; ++li) {
        const size_t ci = size_t(bWet[li]);
        const auto& cell = ws.cells[ci];
        double diag = dirichletCoast ? (grid.area[ci] * dragInvL2) : 0.0;
        const uint8_t deg = grid.degree[ci];
        for (uint8_t k = 0; k < deg; ++k) {
            const double w = grid.edges[size_t(grid.cellEdges[ci][k])].weight;
            if (cell.across[k] != grid.cells || dirichletCoast) diag += w;
        }
        invD[li] = diag > 1.0e-30 ? (1.0 / diag) : 0.0;
        r[li] = ws.pcgRhs[li];
        rhsNorm2 += r[li] * r[li];
    }
    if (rhsNorm2 <= 1.0e-60) return;

    auto applyOp = [&](const std::vector<double>& x, std::vector<double>& out) {
        for (size_t li = 0; li < m; ++li) {
            const size_t ci = size_t(bWet[li]);
            const auto& cell = ws.cells[ci];
            double diag = dirichletCoast ? (grid.area[ci] * dragInvL2) : 0.0;
            double off = 0.0;
            const uint8_t deg = grid.degree[ci];
            for (uint8_t k = 0; k < deg; ++k) {
                const double w = grid.edges[size_t(grid.cellEdges[ci][k])].weight;
                const int32_t j = cell.across[k];
                if (j != grid.cells) { diag += w; off += w * x[size_t(ws.cellToLocal[size_t(j)])]; }
                else if (dirichletCoast) diag += w;
            }
            out[li] = diag * x[li] - off;
        }
    };
    auto projectPrecond = [&]() {
        double mean = 0.0;
        for (size_t li = 0; li < m; ++li) { z[li] = invD[li] * r[li]; mean += z[li]; }
        if (!dirichletCoast) {
            mean /= double(m);
            for (size_t li = 0; li < m; ++li) z[li] -= mean;
        }
    };

    projectPrecond();
    p = z;
    double rz = 0.0;
    for (size_t li = 0; li < m; ++li) rz += r[li] * z[li];
    const int maxIters = std::max(80, int(6.0 * std::sqrt(double(m))));
    const double tol2 = 1.0e-12 * rhsNorm2;
    for (int iter = 0; iter < maxIters; ++iter) {
        applyOp(p, ap);
        double pAp = 0.0;
        for (size_t li = 0; li < m; ++li) pAp += p[li] * ap[li];
        if (pAp <= 1.0e-60) break;
        const double alpha = rz / pAp;
        double r2 = 0.0;
        for (size_t li = 0; li < m; ++li) {
            sol[li] += alpha * p[li];
            r[li] -= alpha * ap[li];
            r2 += r[li] * r[li];
        }
        if (r2 <= tol2) break;
        projectPrecond();
        double rzNext = 0.0;
        for (size_t li = 0; li < m; ++li) rzNext += r[li] * z[li];
        if (std::abs(rz) <= 1.0e-60) break;
        const double beta = rzNext / rz;
        for (size_t li = 0; li < m; ++li) p[li] = z[li] + beta * p[li];
        rz = rzNext;
    }
}

} // namespace

// Linearized UNESCO/TEOS-10 surface seawater density EOS (IOC, SCOR & IAPSO 2010, §§2.5, A.4).
double seawaterDensityKgM3(double tempK, double salinityKgM3) {
    const double t = std::isfinite(tempK) ? tempK : TeosRefTempK;
    const double sal = std::isfinite(salinityKgM3) ? std::max(0.0, salinityKgM3) : TeosRefSalinityKgM3;
    const double rho = TeosRefDensityKgM3
        * (1.0 - AlphaT * (t - TeosRefTempK) + BetaS * (sal - TeosRefSalinityKgM3));
    return std::clamp(rho, 900.0, 1300.0);
}

void solveBasinOverturningFlow(const grid::IcoGrid& grid, OceanWorkspace& ws, size_t basin, double omega, bool blendPrev) {
    const auto& bWet = ws.basinWet[basin];
    const size_t m = bWet.size();
    const double prevPsi = blendPrev ? ws.basinOverturnPsiM3S[basin] : 0.0;
    ws.basinOverturnPsiM3S[basin] = 0.0;
    for (int32_t c : bWet) {
        const size_t ci = size_t(c);
        ws.mocUpwellM3S[ci] = 0.0; ws.mocDownwellM3S[ci] = 0.0; ws.overturnVel[ci] = geometry::Vec3{};
        if (!blendPrev) {
            for (uint8_t f = 0; f < ws.cells[ci].openCount; ++f)
                ws.overturnEdgeFluxM3S[size_t(grid.cellEdges[ci][ws.cells[ci].openFaces[f]])] = 0.0;
        }
    }
    if (m < 2) return;

    double bArea = 0.0, rhoSum = 0.0;
    for (size_t li = 0; li < m; ++li) {
        const size_t ci = size_t(bWet[li]);
        ws.cellToLocal[ci] = int32_t(li);
        bArea += grid.area[ci];
        rhoSum += grid.area[ci] * seawaterDensityKgM3(ws.sst[ci], ws.sal[ci]);
    }
    const double rhoBar = bArea > 0.0 ? (rhoSum / bArea) : TeosRefDensityKgM3;
    const double rhoAbyss = seawaterDensityKgM3(ws.basinDeepTemp[basin], ws.basinTargetSal[basin]);
    const double rhoSinkRef = std::max(rhoBar, rhoAbyss);

    std::array<double, 2> hemArea{}, polarArea{}, polarExcess{}, psiHem{};
    for (int32_t c : bWet) {
        const size_t ci = size_t(c);
        const size_t h = ws.sinLatV[ci] < 0.0 ? 1u : 0u;
        const double mLat = std::clamp((std::abs(ws.sinLatV[ci]) - 0.74) / 0.12, 0.0, 1.0);
        const double dRho = std::max(0.0, seawaterDensityKgM3(ws.sst[ci], ws.sal[ci]) - rhoSinkRef);
        hemArea[h] += grid.area[ci];
        polarArea[h] += grid.area[ci] * mLat;
        polarExcess[h] += grid.area[ci] * mLat * dRho;
    }
    const double fRef = std::max(2.0e-5, 2.0 * omega * 0.82);
    for (size_t h = 0; h < 2; ++h) {
        if (!(polarArea[h] > 0.0) || !(polarExcess[h] > 0.0)) continue;
        const double meanDRho = polarExcess[h] / polarArea[h];
        const double gPrime = physics::Gravity * (meanDRho / TeosRefDensityKgM3);
        const double psiGeo = 0.85 * (gPrime * ThermoclineDepth * ThermoclineDepth) / fRef;
        const double areaScale = std::min(1.8, hemArea[h] / RefHemisphereAreaM2);
        psiHem[h] = std::min(psiGeo * areaScale, 7.5e-7 * hemArea[h]);
    }
    const double psiTotal = psiHem[0] + psiHem[1];
    ws.basinOverturnPsiM3S[basin] = blendPrev ? (0.5 * prevPsi + 0.5 * psiTotal) : psiTotal;
    if (psiTotal <= 1.0) {
        if (!blendPrev || prevPsi <= 1.0) {
            for (int32_t c : bWet)
                for (uint8_t f = 0; f < ws.cells[size_t(c)].openCount; ++f)
                    ws.overturnEdgeFluxM3S[size_t(grid.cellEdges[size_t(c)][ws.cells[size_t(c)].openFaces[f]])] = 0.0;
            return;
        }
        ws.mocPhi.assign(m, 0.0);
        ws.mocPsi.assign(m, 0.0);
    } else {
        // Balanced polar deep-water sinking W_down and broad low-density upwelling W_up (Stommel & Arons 1960).
        double upWeightSum = 0.0;
        ws.pcgRhs.assign(m, 0.0);
        for (size_t li = 0; li < m; ++li) {
            const size_t ci = size_t(bWet[li]);
            const double mLat = std::clamp((std::abs(ws.sinLatV[ci]) - 0.74) / 0.12, 0.0, 1.0);
            const double rho = seawaterDensityKgM3(ws.sst[ci], ws.sal[ci]);
            const double upW = grid.area[ci] * std::max(0.0, rhoBar - rho) * (0.2 + 0.8 * (1.0 - mLat));
            ws.pcgRhs[li] = upW;
            upWeightSum += upW;
        }
        for (size_t li = 0; li < m; ++li) {
            const size_t ci = size_t(bWet[li]);
            const size_t h = ws.sinLatV[ci] < 0.0 ? 1u : 0u;
            const double mLat = std::clamp((std::abs(ws.sinLatV[ci]) - 0.74) / 0.12, 0.0, 1.0);
            const double dRho = std::max(0.0, seawaterDensityKgM3(ws.sst[ci], ws.sal[ci]) - rhoSinkRef);
            const double wDown = polarExcess[h] > 0.0 ? (psiHem[h] * (grid.area[ci] * mLat * dRho) / polarExcess[h]) : 0.0;
            const double wUp = upWeightSum > 0.0 ? (psiTotal * ws.pcgRhs[li] / upWeightSum) : (psiTotal * grid.area[ci] / bArea);
            ws.pcgRhs[li] = wUp - wDown;
        }
        solveBasinPoissonPCG(grid, ws, bWet, false, 0.0, ws.mocPhi);

        // Sinking-driven cyclonic subpolar baroclinic gyre (Stommel & Arons 1960; Rahmstorf 2002).
        const double dragInvL2 = 1.0 / (BaroclinicDragLenM * BaroclinicDragLenM);
        for (size_t li = 0; li < m; ++li) {
            const size_t ci = size_t(bWet[li]);
            const size_t h = ws.sinLatV[ci] < 0.0 ? 1u : 0u;
            const double arg = (std::abs(ws.sinLatV[ci]) - 0.78) / 0.16;
            const double bell = core::approx::exp(-arg * arg);
            ws.pcgRhs[li] = (h == 0u ? -1.0 : 1.0) * 9.5 * psiHem[h] * dragInvL2 * grid.area[ci] * bell;
        }
        solveBasinPoissonPCG(grid, ws, bWet, true, dragInvL2, ws.mocPsi);
    }

    auto psiDual = [&](int32_t triIdx, int32_t bId) -> double {
        const auto& tv = grid.triangles[size_t(triIdx)].v;
        for (int32_t v : tv) if (ws.cells[size_t(v)].depth <= 0.0 || ws.cells[size_t(v)].basin != bId) return 0.0;
        return (ws.mocPsi[size_t(ws.cellToLocal[size_t(tv[0])])] + ws.mocPsi[size_t(ws.cellToLocal[size_t(tv[1])])]
                + ws.mocPsi[size_t(ws.cellToLocal[size_t(tv[2])])]) / 3.0;
    };
    const int32_t bId = int32_t(basin);
    for (int32_t c : bWet) {
        const size_t ci = size_t(c);
        const auto& cell = ws.cells[ci];
        for (uint8_t f = 0; f < cell.openCount; ++f) {
            const size_t eIdx = size_t(grid.cellEdges[ci][cell.openFaces[f]]);
            const auto& e = grid.edges[eIdx];
            if (e.left != c) continue;
            const double qPot = e.weight * (ws.mocPhi[size_t(ws.cellToLocal[size_t(e.left)])]
                                            - ws.mocPhi[size_t(ws.cellToLocal[size_t(e.right)])]);
            const geometry::Vec3 pA = grid.triangles[size_t(e.triA)].circumcentre;
            const geometry::Vec3 pB = grid.triangles[size_t(e.triB)].circumcentre;
            const double orient = dot(cross(e.normal, normalized(pA + pB)), pB - pA) >= 0.0 ? 1.0 : -1.0;
            const double qNew = qPot + orient * (psiDual(e.triB, bId) - psiDual(e.triA, bId));
            ws.overturnEdgeFluxM3S[eIdx] = blendPrev ? (0.5 * ws.overturnEdgeFluxM3S[eIdx] + 0.5 * qNew) : qNew;
        }
    }
    for (int32_t c : bWet) {
        const size_t ci = size_t(c);
        const auto& cell = ws.cells[ci];
        const double effMix = std::min(MixedDepth, std::max(MinMixedDepthM, cell.depth));
        double div = 0.0, perim = 0.0;
        geometry::Vec3 vel{};
        for (uint8_t f = 0; f < cell.openCount; ++f) {
            const size_t eIdx = size_t(grid.cellEdges[ci][cell.openFaces[f]]);
            const auto& e = grid.edges[eIdx];
            const double sign = e.left == c ? 1.0 : -1.0;
            const double q = ws.overturnEdgeFluxM3S[eIdx] * sign;
            div += q;
            vel = vel + (e.normal * sign) * (q / effMix);
            perim += e.length;
        }
        ws.mocUpwellM3S[ci] = std::max(0.0, div);
        ws.mocDownwellM3S[ci] = std::max(0.0, -div);
        if (perim > 0.0) {
            vel = vel * (2.0 / perim);
            vel = vel - grid.centre[ci] * dot(vel, grid.centre[ci]);
            const double spd = length(vel);
            if (spd > 1.0) vel = vel * (1.0 / spd);
            ws.overturnVel[ci] = vel;
        }
    }
}

} // namespace derivean::ocean
