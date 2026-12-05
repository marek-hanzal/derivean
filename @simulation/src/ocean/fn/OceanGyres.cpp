#include "ocean/fn/OceanInternal.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::ocean {
namespace {

// Reconstructs cell-centered tangent velocity u = r_hat x grad(psi) from streamfunction psi on IcoGrid,
// using per-face boundary streamfunction slots (psi_m on Godfrey islands, 0 on reference continent).
geometry::Vec3 streamVelocityAt(const grid::IcoGrid& grid, const std::vector<double>& psi, const MarineCell& cell, int32_t c) {
    const size_t i = size_t(c);
    const geometry::Vec3 u = grid.centre[i];
    const uint8_t deg = grid.degree[i];
    geometry::Vec3 gradPsi{};
    double wSum = 0.0;
    for (uint8_t k = 0; k < deg; ++k) {
        const grid::IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
        const double sign = (e.left == c) ? 1.0 : -1.0;
        const double psiNb = psi[size_t(cell.psiIdx[k])];
        const double dPsi = (psiNb - psi[i]) / std::max(e.distance, 1.0);
        gradPsi = gradPsi + e.normal * (sign * dPsi * e.length);
        wSum += e.length;
    }
    if (wSum > 0.0) gradPsi = gradPsi * (2.0 / wSum); // 2/sum(L) corrects 2D isotropic projection of unit normals
    gradPsi = gradPsi - u * dot(gradPsi, u);
    return cross(u, gradPsi);
}

} // namespace

void solveOceanGyres(const OceanSolveInput& input, OceanWorkspace& ws, std::span<const geometry::Vec3> surfaceWind,
                     double omega, double rhoAir, double rhoWater, core::Workers* workers) {
    const grid::IcoGrid& grid = input.grid;
    auto& ocean = input.ocean;
    const size_t n = size_t(grid.cells);
    const bool hasWind = surfaceWind.size() == n;
    // Stommel (1948) Eq. 14 / Vallis (2017) §19.1: western boundary layer width L_S = 100 km
    // sets bottom drag r = L_S * beta_mid, strictly independent of mesh spacing grid.meanSpacing.
    const double betaMid = 2.0 * omega * (0.5 * std::numbers::sqrt2) / geometry::PlanetRadius;
    const double rStommel = StommelBoundaryWidthM * betaMid;
    // Ekman (1905) / Gill (1982) §9.3: Ekman layer depth D_E = sqrt(2 A_z / |f|) meets the
    // mixed-layer base H_m at |f| = 2 A_z / H_m^2, setting the equatorial viscous friction rate r_E.
    constexpr double EkmanFriction = 2.0 * VerticalEddyViscosity / (MixedDepth * MixedDepth);
    constexpr double MaxEkmanUpwell = MixedDepth * EkmanFriction;

    // 1. Surface wind stress tau (Large & Pond 1981; Powell et al. 2003) and Ekman volume transport U_E (Ekman 1905).
    ws.tau.assign(n, geometry::Vec3{});
    ws.ekman.assign(n, geometry::Vec3{});
    ws.eastDir.resize(n);
    ws.northDir.resize(n);
    ws.cosLatV.resize(n);
    ws.sinLatV.resize(n);

    const auto evalStress = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const geometry::Vec3 u = grid.centre[i];
            ws.sinLatV[i] = u.z;
            ws.cosLatV[i] = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
            const geometry::SurfaceFrame f = geometry::geographicFrame(u);
            ws.eastDir[i] = f.first;
            ws.northDir[i] = f.second;
            if (ws.cells[i].depth <= 0.0) continue;

            const geometry::Vec3 rawWind = hasWind ? surfaceWind[i] : prevailingWind(u, omega);
            const double rawSpd = length(rawWind);
            const double spd = std::min(rawSpd, DragSaturationWindMs);
            const double cd = spd <= 11.0 ? 1.2e-3 : (0.49 + 0.065 * std::min(spd, 25.0)) * 1.0e-3;
            const geometry::Vec3 wind = rawSpd > DragSaturationWindMs ? rawWind * (DragSaturationWindMs / rawSpd) : rawWind;
            ws.tau[i] = wind * (rhoAir * cd * spd);

            const double cor = 2.0 * omega * u.z;
            const double ekCoef = cor / (rhoWater * (cor * cor + EkmanFriction * EkmanFriction));
            ws.ekman[i] = cross(ws.tau[i], u) * ekCoef;
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalStress, 256);
    else evalStress(0, grid.cells);

    // 2. Finite-volume wind-stress curl (nabla x tau)_r and Ekman divergence w_E = nabla . U_E on wet cells.
    ws.curlRhs.assign(n, 0.0);
    const auto evalCurl = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const auto& cell = ws.cells[i];
            if (cell.depth <= 0.0) continue;
            const uint8_t deg = grid.degree[i];
            double curlSum = 0.0;
            double ekDivSum = 0.0;
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t j = cell.across[k];
                const grid::IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                const double sign = (e.left == c) ? 1.0 : -1.0;
                const geometry::Vec3 nOut = e.normal * sign;
                const geometry::Vec3 tCcw = cross(grid.centre[i], nOut);
                // Neumann extrapolation tau[i] on dry coastal edges preserves zero curl under uniform wind stress.
                const geometry::Vec3 tauEdge = j == grid.cells ? ws.tau[i] : (ws.tau[i] + ws.tau[size_t(j)]) * 0.5;
                curlSum += dot(tauEdge, tCcw) * e.length;
                if (j != grid.cells)
                    ekDivSum += dot((ws.ekman[i] + ws.ekman[size_t(j)]) * 0.5, nOut) * e.length;
            }
            ws.curlRhs[i] = (curlSum / grid.area[i]) / (rhoWater * ThermoclineDepth);
            const double wEk = ekDivSum / grid.area[i];
            ocean.oceanUpwelling[i] = float(std::clamp(wEk, -MaxEkmanUpwell, MaxEkmanUpwell));
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalCurl, 256);
    else evalCurl(0, grid.cells);

    // 3. Per-basin Patankar (1980) hybrid Stommel + Godfrey (1989) island-rule BiCGSTAB solve.
    solveBasinGyres(input, ws, omega, rStommel, rhoWater, workers);

    // 4. Reconstruct wind-driven surface currents u_o = SurfaceModeGain * (r_hat x grad(psi)) (capped to 2.0 m/s peak)
    // and exact divergence-free dual-edge barotropic volume fluxes Q_e = H * (psi_end - psi_start) (Stokes' theorem).
    const auto evalVelocity = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            if (ws.cells[i].depth <= 0.0) continue;
            geometry::Vec3 vel = streamVelocityAt(grid, ws.psi, ws.cells[i], int32_t(c)) * SurfaceModeGain;
            const double spd = length(vel);
            if (spd > 2.0) vel = vel * (2.0 / spd);
            ocean.oceanCurrent[i] = vel;
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalVelocity, 256);
    else evalVelocity(0, grid.cells);

    auto psiAtDualVertex = [&](int32_t triIdx, int32_t cL, int32_t cR, int32_t basin) -> double {
        const auto& tv = grid.triangles[size_t(triIdx)].v;
        const int32_t c3 = (tv[0] != cL && tv[0] != cR) ? tv[0] : ((tv[1] != cL && tv[1] != cR) ? tv[1] : tv[2]);
        if (ws.cells[size_t(c3)].depth > 0.0 && ws.cells[size_t(c3)].basin == basin)
            return (ws.psi[size_t(cL)] + ws.psi[size_t(cR)] + ws.psi[size_t(c3)]) / 3.0;
        const uint8_t deg = grid.degree[size_t(cL)];
        for (uint8_t k = 0; k < deg; ++k)
            if (grid.neighbors[size_t(cL)][k] == c3) return ws.psi[size_t(ws.cells[size_t(cL)].psiIdx[k])];
        return 0.0;
    };
    const int nEdges = int(grid.edges.size());
    const auto evalEdgeFlux = [&](int begin, int end) {
        for (int ei = begin; ei < end; ++ei) {
            const auto& e = grid.edges[size_t(ei)];
            const auto& cellL = ws.cells[size_t(e.left)];
            const auto& cellR = ws.cells[size_t(e.right)];
            if (cellL.depth <= 0.0 || cellR.depth <= 0.0 || ws.heads[size_t(e.left)] != ws.heads[size_t(e.right)]) {
                ocean.barotropicEdgeFluxM3S[size_t(ei)] = 0.0;
                continue;
            }
            const geometry::Vec3 pA = grid.triangles[size_t(e.triA)].circumcentre;
            const geometry::Vec3 pB = grid.triangles[size_t(e.triB)].circumcentre;
            const double psiA = psiAtDualVertex(e.triA, e.left, e.right, cellL.basin);
            const double psiB = psiAtDualVertex(e.triB, e.left, e.right, cellL.basin);
            const double orient = dot(cross(e.normal, normalized(pA + pB)), pB - pA) >= 0.0 ? 1.0 : -1.0;
            ocean.barotropicEdgeFluxM3S[size_t(ei)] = ThermoclineDepth * orient * (psiB - psiA);
        }
    };
    if (workers && nEdges >= 2048) workers->parallelFor(nEdges, evalEdgeFlux, 512);
    else evalEdgeFlux(0, nEdges);
}

OceanTransectFlux measureOceanTransect(const grid::IcoGrid& grid, const OceanState& ocean,
                                       std::span<const float> elevation, std::span<const uint8_t> transectSides,
                                       std::span<const double> freshwaterLevel) {
    OceanTransectFlux out{};
    const size_t n = size_t(grid.cells);
    if (elevation.size() != n || transectSides.size() != n || ocean.oceanCurrent.size() != n ||
        ocean.seaSurfaceTemp.size() != n || ocean.oceanSalinity.size() != n) return out;
    const bool hasFresh = freshwaterLevel.size() == n;
    const bool hasEdgeFlux = ocean.barotropicEdgeFluxM3S.size() == grid.edges.size();
    auto wetDepth = [&](int32_t c, double& headOut) -> double {
        headOut = marineLevelAt(ocean, elevation, size_t(c));
        if (headOut == DryWaterLevel) return 0.0;
        const double fl = hasFresh ? std::max(double(elevation[size_t(c)]), freshwaterLevel[size_t(c)])
                                   : double(elevation[size_t(c)]);
        return std::max(0.0, headOut - fl);
    };
    for (size_t ei = 0; ei < grid.edges.size(); ++ei) {
        const auto& e = grid.edges[ei];
        const uint8_t sL = transectSides[size_t(e.left)], sR = transectSides[size_t(e.right)];
        if (!((sL == 1 && sR == 2) || (sL == 2 && sR == 1))) continue;
        const int32_t a = (sL == 1) ? e.left : e.right;
        const int32_t b = (sL == 1) ? e.right : e.left;
        double hA = DryWaterLevel, hB = DryWaterLevel;
        const double dA = wetDepth(a, hA), dB = wetDepth(b, hB);
        if (dA <= 0.0 || dB <= 0.0 || hA != hB) continue;
        const double sign12 = (sL == 1) ? 1.0 : -1.0;
        const double hEff = std::min(ThermoclineDepth, 0.5 * (dA + dB));
        const double qEdge = hasEdgeFlux
            ? ocean.barotropicEdgeFluxM3S[ei] * sign12
            : dot((ocean.oceanCurrent[size_t(a)] + ocean.oceanCurrent[size_t(b)]) * (0.5 / SurfaceModeGain),
                  e.normal * sign12) * hEff * e.length;
        const double tA = double(ocean.seaSurfaceTemp[size_t(a)]), tB = double(ocean.seaSurfaceTemp[size_t(b)]);
        const double sA = double(ocean.oceanSalinity[size_t(a)]), sB = double(ocean.oceanSalinity[size_t(b)]);
        const double tEdge = 0.5 * (tA + tB), sEdge = 0.5 * (sA + sB);
        const double rhoW = std::clamp(1000.0 + 0.78 * sEdge - 0.20 * (tEdge - 277.15), 900.0, 1300.0);
        const double diffT = -EddyLateralDiffusivity * hEff * (tB - tA) * e.weight;
        const double diffS = -EddyLateralDiffusivity * hEff * (sB - sA) * e.weight;
        out.volumeTransportM3S += qEdge;
        out.heatFluxW += rhoW * LiquidWaterHeatCapacityJkgK * (tEdge * qEdge + diffT);
        out.saltFluxKgS += sEdge * qEdge + diffS;
        ++out.wetEdges;
    }
    return out;
}

} // namespace derivean::ocean
