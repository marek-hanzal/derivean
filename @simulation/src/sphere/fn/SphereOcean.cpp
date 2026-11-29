// Cohesive coupled spherical ocean & sea-ice solver on IcoGrid (~295 lines): Large & Pond (1981) wind stress, Ekman (1905)
// upwelling, Stommel (1948) barotropic gyres, Stommel (1961) thermohaline SST/salinity & Millero (1978) sea-ice feedback.
#include "sphere/fn/SphereOcean.hpp"
#include "core/fn/Exact.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double AirDensity = 1.225;       // kg/m³
constexpr double DragCoeff = 1.3e-3;       // Large & Pond (1981) neutral ocean wind drag coefficient
constexpr double WaterDensity = 1025.0;    // kg/m³
constexpr double GyreDepth = 100.0;        // m, effective surface-intensified geostrophic current layer depth H
constexpr double MixedDepth = 60.0;        // m, surface mixed-layer depth for upwelling heat exchange
constexpr double DeepTemp = 275.5;         // K, abyssal cold water temperature (~2.3 °C)
constexpr double FreezeTemp = 271.35;      // K, seawater freezing point (~-1.8 °C)
constexpr double AlphaT = 2.0e-4;          // 1/K thermal expansion coefficient
constexpr double BetaS = 7.6e-4;           // m³/kg haline contraction coefficient
constexpr double ThermalRelaxSec = 110.0 * 86400.0;  // bulk air-sea heat damping (~35 W/m²/K over upper layer)
constexpr double SalinityRelaxSec = 180.0 * 86400.0; // E-P freshwater restoring timescale

// Analytic 3-cell surface wind (m/s, ECEF tangent) used during deep time before SpectralAir spins up.
Vec3 prevailingAirWind(Vec3 u, double omegaRatio) {
    const double lat = exact::asin(std::clamp(u.z, -1.0, 1.0));
    const double cosLat = exact::cos(lat);
    const SurfaceFrame f = geographicFrame(u); // f.first = east, f.second = north
    const double speedScale = std::clamp(0.75 + 0.25 * omegaRatio, 0.5, 1.6);
    const double uEast = -9.5 * exact::cos(lat * 4.0) * speedScale;
    const double vNorth = -2.4 * exact::sin(lat * 6.0) * cosLat * speedScale;
    return f.first * uEast + f.second * vNorth;
}

// Reconstructs cell-centered tangent velocity u = r_hat x grad(psi) from streamfunction psi on IcoGrid.
Vec3 streamVelocityAt(const IcoGrid& grid, const std::vector<double>& psi, const std::vector<uint8_t>& wet, int32_t c) {
    const size_t i = size_t(c);
    const Vec3 u = grid.centre[i];
    const uint8_t deg = grid.degree[i];
    Vec3 gradPsi{};
    double wSum = 0.0;
    for (uint8_t k = 0; k < deg; ++k) {
        const int32_t nb = grid.neighbors[i][k];
        const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
        const double sign = (e.left == c) ? 1.0 : -1.0;
        const double psiNb = wet[size_t(nb)] ? psi[size_t(nb)] : 0.0;
        const double dPsi = (psiNb - psi[i]) / std::max(e.distance, 1.0);
        gradPsi = gradPsi + e.normal * (sign * dPsi * e.length);
        wSum += e.length;
    }
    if (wSum > 0.0) gradPsi = gradPsi * (2.0 / wSum); // 2/sum(L) corrects 2D isotropic projection of unit normals
    gradPsi = gradPsi - u * dot(gradPsi, u);
    return cross(u, gradPsi);
}

} // namespace

double equilibriumOceanSst(double cosLat, double surfaceKelvin, double magma) {
    // Legendre P2 insolation profile (cos^2 lat): ~28 C tropics, ~5 C at 60 deg, freezing polar oceans today;
    // shifts smoothly upward with early Hadean greenhouse / cooling excess above 288 K.
    const double excessK = std::max(0.0, surfaceKelvin - 288.0);
    const double base = 269.8 + excessK;
    const double span = std::lerp(32.0, 20.0, std::clamp(excessK / 80.0, 0.0, 1.0));
    const double c2 = cosLat * cosLat;
    const double eq = base + span * c2 + magma * 450.0;
    return std::max(FreezeTemp, eq);
}

void solveSphereOcean(SpherePlanet& planet, const SpectralAir* air, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    planet.oceanCurrent.assign(n, Vec3{});
    planet.seaSurfaceTemp.assign(n, float(FreezeTemp));
    planet.oceanSalinity.assign(n, float(planet.salinity));
    planet.oceanUpwelling.assign(n, 0.0f);
    planet.seaIce.assign(n, 0.0f);

    if (planet.surfaceWater <= 0.0 || planet.oceanWet.size() != n) return;

    const double omega = std::max(1.0e-6, planet.mantle.omega);
    const double omegaRatio = omega / 7.292115e-5;
    const double dx = std::max(grid.meanSpacing, 50000.0);
    // Stommel (1948) bottom friction r chosen so western boundary layer delta_S = r / beta_mid ~ 0.85 * dx is sharp & resolved.
    const double betaMid = 2.0 * omega * 0.70710678 / PlanetRadius;
    const double rStommel = 0.85 * dx * betaMid;
    const double ekmanFriction = 1.6e-5 * omegaRatio;

    // 1. Surface wind stress tau (Large & Pond 1981) and Ekman volume transport U_E (Ekman 1905) on every wet cell.
    std::vector<Vec3> tau(n);
    std::vector<Vec3> ekman(n);
    std::vector<Vec3> eastDir(n);
    std::vector<Vec3> northDir(n);
    std::vector<double> cosLatV(n, 1.0);
    std::vector<double> sinLatV(n, 0.0);

    const auto evalStress = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const Vec3 u = grid.centre[i];
            sinLatV[i] = u.z;
            cosLatV[i] = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
            const SurfaceFrame f = geographicFrame(u);
            eastDir[i] = f.first;
            northDir[i] = f.second;
            if (!planet.oceanWet[i]) continue;

            // Open-ocean marine 10 m wind retains ~0.65 of geostrophic flow (low sea-surface roughness z0 ~ 2e-4 m),
            // matching SpectralAir's boundary-layer profile at 850 m AGL rather than rough-land damping at 0 m.
            const Vec3 rawWind = air ? sampleSpectralAir(*air, u, 850.0).wind : prevailingAirWind(u, omegaRatio);
            const double rawSpd = length(rawWind);
            const Vec3 wind = rawSpd > 35.0 ? rawWind * (35.0 / rawSpd) : rawWind;
            const double spd = std::min(rawSpd, 35.0);
            tau[i] = wind * (AirDensity * DragCoeff * spd);

            // Regularized Ekman volume transport per unit width U_E = (f / (rho0 * (f^2 + r_E^2))) * (tau x r_hat) [m^2/s].
            const double cor = 2.0 * omega * u.z;
            const double ekCoef = cor / (WaterDensity * (cor * cor + ekmanFriction * ekmanFriction));
            ekman[i] = cross(tau[i], u) * ekCoef;
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, evalStress, 2048);
    else evalStress(0, grid.cells);

    // 2. Finite-volume wind-stress curl (nabla x tau)_r and Ekman divergence w_E = nabla . U_E on wet cells.
    std::vector<double> curlRhs(n, 0.0);
    const auto evalCurl = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            if (!planet.oceanWet[i]) continue;
            const uint8_t deg = grid.degree[i];
            double curlSum = 0.0;
            double ekDivSum = 0.0;
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[i][k];
                const size_t j = size_t(nb);
                const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                const double sign = (e.left == c) ? 1.0 : -1.0;
                const Vec3 nOut = e.normal * sign;
                const Vec3 tCcw = cross(grid.centre[i], nOut);
                // Neumann extrapolation tau[i] on dry coastal edges preserves zero curl under uniform wind stress.
                const Vec3 tauEdge = planet.oceanWet[j] ? (tau[i] + tau[j]) * 0.5 : tau[i];
                curlSum += dot(tauEdge, tCcw) * e.length;
                if (planet.oceanWet[j]) {
                    ekDivSum += dot((ekman[i] + ekman[j]) * 0.5, nOut) * e.length;
                }
            }
            curlRhs[i] = (curlSum / grid.area[i]) / (WaterDensity * GyreDepth);
            const double wEk = ekDivSum / grid.area[i];
            planet.oceanUpwelling[i] = float(std::clamp(wEk, -8.0e-5, 8.0e-5));
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, evalCurl, 2048);
    else evalCurl(0, grid.cells);

    // 3. Deterministic East-to-West Gauss-Seidel SOR relaxation of Stommel barotropic vorticity equation:
    //      -r nabla^2(psi) - beta d(psi)/dx = -(nabla x tau)_r / (rho0 * H),   psi = 0 on dry land.
    //    Visiting wet cells from East to West aligns with westward Rossby characteristics so Sverdrup interior
    //    transport integrates across entire ocean basins in a single sweep (resolution-independent convergence).
    std::vector<int32_t> wetOrder;
    wetOrder.reserve(n);
    std::vector<double> lonV(n, 0.0);
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        if (!planet.oceanWet[i]) continue;
        lonV[i] = exact::atan2(grid.centre[i].y, grid.centre[i].x);
        wetOrder.push_back(c);
    }
    std::sort(wetOrder.begin(), wetOrder.end(), [&](int32_t a, int32_t b) {
        return lonV[size_t(a)] != lonV[size_t(b)] ? (lonV[size_t(a)] > lonV[size_t(b)]) : (a < b);
    });

    std::vector<double> psi(n, 0.0);
    constexpr int GyreIters = 48;
    constexpr double OmegaSor = 1.25;
    for (int iter = 0; iter < GyreIters; ++iter) {
        for (int32_t c : wetOrder) {
            const size_t i = size_t(c);
            const double beta = 2.0 * omega * cosLatV[i] / PlanetRadius;
            const double invA = 1.0 / grid.area[i];
            const uint8_t deg = grid.degree[i];
            double diag = 0.0;
            double off = 0.0;
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[i][k];
                const size_t j = size_t(nb);
                const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                const double sign = (e.left == c) ? 1.0 : -1.0;
                const double psiNb = planet.oceanWet[j] ? psi[j] : 0.0;

                // Diffusion term: (r / A_i) * weight * (psi_i - psi_nb)
                const double diffC = rStommel * invA * e.weight;
                diag += diffC;
                off += diffC * psiNb;

                // Exact finite-volume eastern upwind flux: (beta / A_i) * (n_out . e_east) * L_e * (psi_i - psi_nb)
                const double eastProj = dot(e.normal * sign, eastDir[i]);
                if (eastProj > 0.0) {
                    const double betaC = beta * eastProj * e.length * invA;
                    diag += betaC;
                    off += betaC * psiNb;
                }
            }
            const double target = diag > 1e-30 ? (off - curlRhs[i]) / diag : 0.0;
            psi[i] = psi[i] + OmegaSor * (target - psi[i]);
        }
    }

    // 4. Reconstruct wind-driven surface currents u_o = r_hat x grad(psi) (m/s, capped to physical 2.0 m/s peak).
    std::vector<double> sst(n, FreezeTemp), sal(n, planet.salinity), eqSst(n, FreezeTemp), targetSal(n, planet.salinity);
    const double meanSal = std::max(0.0, planet.salinity);
    const double salScale = std::min(1.5, meanSal / 35.0);
    const double salLo = std::max(0.0, meanSal * 0.70);
    const double salHi = meanSal * 1.26;
    const double excessK = std::max(0.0, planet.surfaceKelvin - 288.0);
    const double deepTemp = DeepTemp + 0.85 * excessK;
    const double maxSst = std::max(340.0, planet.surfaceKelvin + 500.0);

    const auto evalCurrents = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            eqSst[i] = equilibriumOceanSst(cosLatV[i], planet.surfaceKelvin, double(planet.magmaShare[i]));
            sst[i] = eqSst[i];
            const double absSin = std::abs(sinLatV[i]);
            const double subtropEvap = exact::exp(-exact::pow((absSin - 0.42) / 0.20, 2.0));
            const double precipNorm = planet.precipitation.size() == n ? double(planet.precipitation[i]) : 1.0;
            targetSal[i] = meanSal > 0.0
                ? std::clamp(meanSal + salScale * (2.2 * subtropEvap - 1.1 * (precipNorm - 0.8)), salLo, salHi)
                : 0.0;
            sal[i] = targetSal[i];
            if (!planet.oceanWet[i]) continue;

            Vec3 vel = streamVelocityAt(grid, psi, planet.oceanWet, int32_t(c));
            const double spd = length(vel);
            if (spd > 2.0) vel = vel * (2.0 / spd);
            planet.oceanCurrent[i] = vel;
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, evalCurrents, 2048);
    else evalCurrents(0, grid.cells);

    // 5. Coupled steady-state SST, salinity, sea ice (Millero 1978; Budyko 1969) & thermohaline overturning (Stommel 1961):
    //    Strictly diagonally dominant upwind M-matrix Gauss-Seidel (resolution-independent, unconditional max principle).
    constexpr double Kappa = 2500.0; // m²/s mesoscale eddy lateral diffusivity
    constexpr double InvTauT = 1.0 / ThermalRelaxSec;
    constexpr double InvTauS = 1.0 / SalinityRelaxSec;
    std::vector<Vec3> totalVel(n);
    std::vector<double> ice(n, 0.0);

    auto seaIceAt = [&](size_t i) -> double {
        if (!planet.oceanWet[i] || planet.magmaShare[i] >= 0.05f) return 0.0;
        // Millero (1978) seawater freezing point depression T_f(S) ~ 273.15 - 0.054 * S.
        const double tFreeze = std::clamp(273.15 - 0.054 * sal[i], 270.5, 273.15);
        return std::clamp((tFreeze + 2.2 - sst[i]) / 2.4, 0.0, 1.0);
    };

    for (int outer = 0; outer < 3; ++outer) {
        double nhDense = 0.0, nhArea = 0.0, shDense = 0.0, shArea = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!planet.oceanWet[i]) continue;
            ice[i] = seaIceAt(i);
            const double rhoAnom = std::max(0.0, -AlphaT * (sst[i] - 285.0) + BetaS * (sal[i] - meanSal));
            if (sinLatV[i] > 0.70) nhDense += rhoAnom * grid.area[i], nhArea += grid.area[i];
            else if (sinLatV[i] < -0.70) shDense += rhoAnom * grid.area[i], shArea += grid.area[i];
        }
        const double nhAmoc = nhArea > 0.0 ? std::clamp((nhDense / nhArea) * 28.0, 0.0, 0.14) : 0.0;
        const double shAmoc = shArea > 0.0 ? std::clamp((shDense / shArea) * 28.0, 0.0, 0.14) : 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!planet.oceanWet[i]) continue;
            const double hemiAmoc = sinLatV[i] >= 0.0 ? nhAmoc : -shAmoc;
            const double poleMod = exact::sin(std::abs(sinLatV[i]) * std::numbers::pi);
            totalVel[i] = planet.oceanCurrent[i] + northDir[i] * (hemiAmoc * poleMod);
        }

        for (int sweep = 0; sweep < 10; ++sweep) {
            for (int32_t c = 0; c < grid.cells; ++c) {
                const size_t i = size_t(c);
                if (!planet.oceanWet[i]) continue;
                const double tFreeze = std::clamp(273.15 - 0.054 * sal[i], 270.5, 273.15);
                // Budyko (1969) / Sellers (1969) ice-albedo radiative feedback cools ice-covered polar waters toward T_f.
                const double effEqSst = std::max(tFreeze, eqSst[i] - 3.5 * ice[i]);
                const uint8_t deg = grid.degree[i];
                const double invA = 1.0 / grid.area[i];
                double cSum = 0.0, tRhs = effEqSst * InvTauT, sRhs = targetSal[i] * InvTauS;
                for (uint8_t k = 0; k < deg; ++k) {
                    const size_t j = size_t(grid.neighbors[i][k]);
                    if (!planet.oceanWet[j]) continue;
                    const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                    const double sign = (e.left == c) ? 1.0 : -1.0;
                    const double flux = dot((totalVel[i] + totalVel[j]) * 0.5, e.normal * sign) * e.length;
                    const double cij = (std::max(0.0, -flux) + Kappa * e.weight) * invA;
                    cSum += cij;
                    tRhs += cij * sst[j];
                    sRhs += cij * sal[j];
                }
                const double upwell = sst[i] > deepTemp ? std::max(0.0, double(planet.oceanUpwelling[i])) / MixedDepth : 0.0;
                sst[i] = std::clamp((tRhs + upwell * deepTemp) / (cSum + InvTauT + upwell), tFreeze, maxSst);
                if (meanSal > 0.0) sal[i] = std::clamp(sRhs / (cSum + InvTauS), salLo, salHi);
            }
        }
    }

    for (size_t i = 0; i < n; ++i) {
        planet.seaSurfaceTemp[i] = float(sst[i]);
        planet.oceanSalinity[i] = float(sal[i]);
        planet.seaIce[i] = float(seaIceAt(i));
    }
}

} // namespace derivean::sim
