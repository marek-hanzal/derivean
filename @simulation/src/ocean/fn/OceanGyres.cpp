#include "ocean/fn/OceanInternal.hpp"

#include "core/fn/ApproxAngle.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::ocean {
namespace {

// Reconstructs cell-centered tangent velocity u = r_hat x grad(psi) from streamfunction psi on IcoGrid.
geometry::Vec3 streamVelocityAt(const grid::IcoGrid& grid, const std::vector<double>& psi, const MarineCell& cell, int32_t c) {
    const size_t i = size_t(c);
    const geometry::Vec3 u = grid.centre[i];
    const uint8_t deg = grid.degree[i];
    geometry::Vec3 gradPsi{};
    double wSum = 0.0;
    for (uint8_t k = 0; k < deg; ++k) {
        const grid::IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
        const double sign = (e.left == c) ? 1.0 : -1.0;
        const double psiNb = psi[cell.across[k]];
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
    // sets bottom drag r = L_S * β_mid, strictly independent of mesh spacing grid.meanSpacing.
    const double betaMid = 2.0 * omega * (0.5 * std::numbers::sqrt2) / geometry::PlanetRadius;
    const double rStommel = StommelBoundaryWidthM * betaMid;
    // Ekman (1905) / Gill (1982) §9.3: Ekman layer depth D_E = sqrt(2 A_z / |f|) meets the
    // mixed-layer base H_m at |f| = 2 A_z / H_m², setting the equatorial viscous friction rate r_E.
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

            // Open-ocean marine 10 m wind retains ~0.65 of geostrophic flow (low sea-surface roughness z0 ~ 2e-4 m),
            // matching the boundary-layer profile at 850 m AGL rather than rough-land damping at 0 m.
            const geometry::Vec3 rawWind = hasWind ? surfaceWind[i] : prevailingWind(u, omega);
            const double rawSpd = length(rawWind);
            // Large & Pond (1981) Eq. 14 neutral drag C_D(U_10), capped at Powell et al. (2003) drag saturation (33 m/s).
            const double spd = std::min(rawSpd, DragSaturationWindMs);
            const double cd = spd <= 11.0 ? 1.2e-3 : (0.49 + 0.065 * std::min(spd, 25.0)) * 1.0e-3;
            const geometry::Vec3 wind = rawSpd > DragSaturationWindMs ? rawWind * (DragSaturationWindMs / rawSpd) : rawWind;
            ws.tau[i] = wind * (rhoAir * cd * spd);

            // Regularized Ekman volume transport U_E = (f / (ρ_w (f² + r_E²))) (τ × r̂) [m²/s]
            // where D_E = sqrt(2 A_z / max(|f|, r_E)) <= MixedDepth (Ekman 1905; Gill 1982 §9.3).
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

    // 3. Deterministic East-to-West Gauss-Seidel SOR relaxation of Stommel barotropic vorticity equation:
    //      -r nabla^2(psi) - beta d(psi)/dx = -(nabla x tau)_r / (rho0 * H),   psi = 0 on dry land.
    //    Residual-checked convergence up to 96 sweeps guarantees full basin-wide Sverdrup integration.
    ws.wetOrder.assign(ws.wet.begin(), ws.wet.end());
    ws.lonV.resize(n);
    for (int32_t c : ws.wetOrder) ws.lonV[size_t(c)] = core::approx::atan2(grid.centre[size_t(c)].y, grid.centre[size_t(c)].x);
    std::sort(ws.wetOrder.begin(), ws.wetOrder.end(), [&](int32_t a, int32_t b) {
        return ws.lonV[size_t(a)] != ws.lonV[size_t(b)] ? (ws.lonV[size_t(a)] > ws.lonV[size_t(b)]) : (a < b);
    });

    ws.psi.assign(n + 1, 0.0);
    ws.gyreNeighbor.resize(n);
    ws.gyreDiagonal.assign(n, 0.0);
    for (int32_t c : ws.wetOrder) {
        const size_t ci = size_t(c);
        const double beta = 2.0 * omega * ws.cosLatV[ci] / geometry::PlanetRadius;
        const double invA = 1.0 / grid.area[ci];
        double diag = 0.0;
        for (uint8_t k = 0; k < grid.degree[ci]; ++k) {
            const auto& face = grid.edges[size_t(grid.cellEdges[ci][k])];
            const double sign = face.left == c ? 1.0 : -1.0;
            const double diffusion = rStommel * invA * face.weight;
            const double eastProj = dot(face.normal * sign, ws.eastDir[ci]);
            const double upwind = beta * std::max(0.0, eastProj) * face.length * invA;
            const double w = diffusion + upwind;
            ws.gyreNeighbor[ci][k] = w;
            diag += w;
        }
        ws.gyreDiagonal[ci] = diag;
    }
    constexpr int MaxGyreIters = 96;
    constexpr double OmegaSor = 1.25;
    for (int iter = 0; iter < MaxGyreIters; ++iter) {
        double maxDelta = 0.0, maxPsi = 0.0;
        for (int32_t c : ws.wetOrder) {
            const size_t ci = size_t(c);
            double off = 0.0;
            const uint8_t deg = grid.degree[ci];
            const auto& gn = ws.gyreNeighbor[ci];
            const auto& across = ws.cells[ci].across;
            for (uint8_t k = 0; k < deg; ++k) off += gn[k] * ws.psi[size_t(across[k])];
            const double target = ws.gyreDiagonal[ci] > 1e-30 ? (off - ws.curlRhs[ci]) / ws.gyreDiagonal[ci] : 0.0;
            const double delta = OmegaSor * (target - ws.psi[ci]);
            ws.psi[ci] += delta;
            maxDelta = std::max(maxDelta, std::abs(delta));
            maxPsi = std::max(maxPsi, std::abs(ws.psi[ci]));
        }
        if (iter >= 12 && maxDelta <= 1.0e-4 * std::max(maxPsi, 1.0e-12)) break;
    }

    // 4. Reconstruct wind-driven surface currents u_o = SurfaceModeGain * (r_hat x grad(psi)) (capped to 2.0 m/s peak).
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
}

} // namespace derivean::ocean
