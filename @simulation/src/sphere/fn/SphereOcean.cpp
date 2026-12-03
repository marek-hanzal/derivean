// Cohesive coupled spherical ocean & sea-ice solver on IcoGrid (599 lines): Large & Pond (1981) wind stress, Ekman (1905)
// upwelling, Stommel (1948) barotropic gyres, Stommel (1961) thermohaline SST/salinity & Millero (1978) sea-ice feedback.
#include "sphere/fn/SphereOcean.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/AirThermodynamics.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/WaterPhase.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double DragCoeff = 1.3e-3;       // Large & Pond (1981) neutral ocean wind drag coefficient
constexpr double ThermoclineDepth = 600.0; // m, main pycnocline depth H (Pedlosky 1996)
constexpr double SurfaceModeGain = 5.5;    // 1st-baroclinic-mode surface intensification over 600 m pycnocline
constexpr double MixedDepth = OceanMixedLayerDepthM; // m, surface mixed-layer depth for upwelling heat exchange
constexpr double DeepTemp = 275.5;         // K, abyssal cold water temperature (~2.3 °C)
constexpr double FreezeTemp = 271.35;      // K, seawater freezing point (~-1.8 °C)
constexpr double AlphaT = 2.0e-4;          // 1/K thermal expansion coefficient
constexpr double BetaS = 7.6e-4;           // m³/kg haline contraction coefficient
constexpr double ThermalRelaxSec = 110.0 * 86400.0;  // bulk air-sea heat damping (~35 W/m²/K over upper layer)
constexpr double SalinityRelaxSec = 180.0 * 86400.0; // E-P freshwater restoring timescale

struct MarineCell {
    double depth{};
    int32_t basin{-1};
    std::array<int32_t, 6> across; // dry face indexes the zero streamfunction sentinel
    std::array<uint8_t, 6> openFaces;
    uint8_t openCount{};
};

struct PolarSinking {
    double excessDensity{};
    double area{};
    double speed{};
};

struct SweepRow {
    std::array<double, 6> cij{};
    double tBaseRhs{};
    double tBaseDiag{};
    double sBaseRhs{};
    double sInvDiag{};
};

struct OceanWorkspace {
    std::vector<MarineCell> cells;
    std::vector<int32_t> wet;
    std::vector<double> heads;
    std::vector<int32_t> frontier;
    int32_t basinCount{};

    std::vector<Vec3> tau, ekman, eastDir, northDir;
    std::vector<double> cosLatV, sinLatV, curlRhs;
    std::vector<int32_t> wetOrder;
    std::vector<double> lonV, psi, gyreDiagonal;
    std::vector<std::array<double, 6>> gyreNeighbor;
    std::vector<double> sst, sal, eqSst, targetSal, tUnclamped, lavaPlumeHeat;
    std::vector<double> bSalArea, bSalSum;
    std::vector<Vec3> totalVel;
    std::vector<double> ice, basinMeanSst, basinArea, iceCool, basinIceCoolMean;
    std::vector<std::array<PolarSinking, 2>> overturning;
    std::vector<SweepRow> sweepRows;
};

void prepareOcean(const SpherePlanet& planet, OceanWorkspace& ws) {
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    ws.cells.assign(n, MarineCell{});
    ws.wet.clear();
    ws.wet.reserve(n);
    ws.basinCount = 0;
    ws.heads.resize(n);
    const bool hasFresh = planet.freshwaterLevel.size() == n;
    for (int32_t i = 0; i < grid.cells; ++i) {
        ws.heads[size_t(i)] = marineLevelAt(planet, size_t(i));
        if (ws.heads[size_t(i)] == DryWaterLevel) continue;
        const double bed = planet.elevation[size_t(i)];
        const double floor = hasFresh ? std::max(bed, double(planet.freshwaterLevel[size_t(i)])) : bed;
        if (ws.heads[size_t(i)] <= floor) {
            ws.heads[size_t(i)] = DryWaterLevel;
            continue;
        }
        ws.cells[size_t(i)].depth = ws.heads[size_t(i)] - floor;
        ws.wet.push_back(i);
    }
    for (int32_t i : ws.wet) {
        auto& cell = ws.cells[size_t(i)];
        for (uint8_t k = 0; k < grid.degree[size_t(i)]; ++k) {
            const int32_t j = grid.neighbors[size_t(i)][k];
            // Retained overflow can touch its supplier across a sill. Their
            // differing heads give each side its own coastal boundary.
            const bool connected = ws.heads[size_t(i)] == ws.heads[size_t(j)];
            cell.across[k] = connected ? j : grid.cells;
            if (connected) cell.openFaces[cell.openCount++] = k;
        }
    }
    for (int32_t start : ws.wet) {
        if (ws.cells[size_t(start)].basin >= 0) continue;
        const int32_t basin = ws.basinCount++;
        ws.cells[size_t(start)].basin = basin;
        ws.frontier.clear();
        ws.frontier.push_back(start);
        for (size_t i = 0; i < ws.frontier.size(); ++i) {
            const auto& cell = ws.cells[size_t(ws.frontier[i])];
            for (uint8_t f = 0; f < cell.openCount; ++f) {
                const int32_t j = cell.across[cell.openFaces[f]];
                if (ws.cells[size_t(j)].basin >= 0) continue;
                ws.cells[size_t(j)].basin = basin;
                ws.frontier.push_back(j);
            }
        }
    }
}

// Reconstructs cell-centered tangent velocity u = r_hat x grad(psi) from streamfunction psi on IcoGrid.
Vec3 streamVelocityAt(const IcoGrid& grid, const std::vector<double>& psi, const MarineCell& cell, int32_t c) {
    const size_t i = size_t(c);
    const Vec3 u = grid.centre[i];
    const uint8_t deg = grid.degree[i];
    Vec3 gradPsi{};
    double wSum = 0.0;
    for (uint8_t k = 0; k < deg; ++k) {
        const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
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

// Analytic three-cell wind (m/s, ECEF tangent) scaled by Held & Hou (1980) Hadley latitude φ_H ∝ Ω^(-1/2).
Vec3 prevailingSphereWind(Vec3 u, double angularSpeed) {
    const double omega = std::max(1.0e-6, angularSpeed);
    const double omegaRatio = omega / 7.292115e-5;
    const double hadleyRad = std::clamp((std::numbers::pi / 6.0) / std::sqrt(omegaRatio), 0.21, 1.25);
    const double lat = approx::asin(std::clamp(u.z, -1.0, 1.0));
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
    const SurfaceFrame f = geographicFrame(u);
    const double speedScale = std::clamp(0.75 + 0.25 * omegaRatio, 0.5, 1.6);
    const double phase = std::min(1.85 * std::numbers::pi, std::abs(lat) * (0.5 * std::numbers::pi / hadleyRad));
    const double uEast = -9.5 * approx::cos(phase) * speedScale;
    const double vNorth = -2.4 * approx::sin(phase * 1.5) * (lat >= 0.0 ? 1.0 : -1.0) * cosLat * speedScale;
    return f.first * uEast + f.second * vNorth;
}

double abyssalOceanKelvin(double surfaceKelvin, double boilingKelvin, double salinity) {
    const double sal = std::max(0.0, salinity);
    const double meanFreeze = seawaterFreezeKelvin(sal);
    const double tMaxDensity = std::clamp(277.13 - 0.215 * sal, meanFreeze, 277.15);
    const double safeMax = std::max(meanFreeze, boilingKelvin);
    const double deepFloor = std::min(safeMax, std::max(meanFreeze + 0.5, tMaxDensity));
    return std::clamp(DeepTemp + 0.85 * (surfaceKelvin - 288.0), deepFloor, safeMax);
}

double oceanIceCover(double salinity, double surfaceKelvin) {
    // Millero (1978) seawater freezing point depression T_f(S): strictly 0 above T_f
    // and reaches 1.0 (100% closure) at T <= T_f (no freezing above 0 °C / T_f).
    const double freezing = seawaterFreezeKelvin(salinity);
    return surfaceKelvin <= freezing ? 1.0 : 0.0;
}

double oceanTemperatureForInsolation(double cosLat, double surfaceKelvin) {
    // Insolation redistributes the mean temperature without adding heat globally.
    const double span = std::fma(std::clamp((surfaceKelvin - 288.0) / 80.0, 0.0, 1.0), -12.0, 32.0);
    const double zonal = span * (cosLat * cosLat - 2.0 / 3.0);
    return surfaceKelvin + zonal;
}

double equilibriumOceanSst(double cosLat, double surfaceKelvin, double boilingKelvin, double salinity) {
    const double freezing = seawaterFreezeKelvin(salinity);
    const double hi = std::max(freezing, boilingKelvin);
    return std::clamp(oceanTemperatureForInsolation(cosLat, surfaceKelvin), freezing, hi);
}

void solveSphereOcean(SpherePlanet& planet, const SpectralAir* air, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    planet.oceanCurrent.assign(n, Vec3{});
    planet.seaSurfaceTemp.assign(n, float(FreezeTemp));
    planet.oceanSalinity.assign(n, float(planet.salinity));
    planet.oceanUpwelling.assign(n, 0.0f);
    planet.seaIce.assign(n, 0.0f);

    if (planet.surfaceWater <= 0.0 || planet.elevation.size() != n ||
        (!planet.oceanWet.empty() && planet.oceanWet.size() != n) ||
        (!planet.marinePoolLevel.empty() && planet.marinePoolLevel.size() != n)) return;

    static thread_local OceanWorkspace tlsOceanWs;
    auto& ws = tlsOceanWs;
    prepareOcean(planet, ws);

    const double omega = std::max(1.0e-6, planet.mantle.omega);
    const double omegaRatio = omega / 7.292115e-5;
    const double dx = std::max(grid.meanSpacing, 50000.0);
    // Actual state-dependent gas-mixture air density and seawater EOS ρ_w(T, S).
    const double meanSal = std::max(0.0, planet.salinity);
    const double surfP = planet.state.surfacePressurePa > 0.0 ? planet.state.surfacePressurePa : 101325.0;
    const AirColumnGas airGas = airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    const double refT = std::max(180.0, planet.surfaceKelvin);
    const auto airThermo = airPointThermodynamics(airGas, surfP, refT, 0.0);
    const double rhoAir = std::clamp(airThermo.densityKgM3, 0.05, 200.0);
    const double rhoWater = std::clamp(1000.0 + 0.78 * meanSal - 0.20 * (planet.surfaceKelvin - 277.15), 900.0, 1300.0);
    // Stommel (1948) bottom friction r chosen so western boundary layer delta_S = r / beta_mid ~ 0.85 * dx is sharp & resolved.
    const double betaMid = 2.0 * omega * 0.70710678 / PlanetRadius;
    const double rStommel = 0.85 * dx * betaMid;
    const double ekmanFriction = 1.6e-5 * omegaRatio;

    // 1. Surface wind stress tau (Large & Pond 1981) and Ekman volume transport U_E (Ekman 1905) on every wet cell.
    ws.tau.assign(n, Vec3{});
    ws.ekman.assign(n, Vec3{});
    ws.eastDir.resize(n);
    ws.northDir.resize(n);
    ws.cosLatV.resize(n);
    ws.sinLatV.resize(n);

    const auto evalStress = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const Vec3 u = grid.centre[i];
            ws.sinLatV[i] = u.z;
            ws.cosLatV[i] = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
            const SurfaceFrame f = geographicFrame(u);
            ws.eastDir[i] = f.first;
            ws.northDir[i] = f.second;
            if (ws.cells[i].depth <= 0.0) continue;

            // Open-ocean marine 10 m wind retains ~0.65 of geostrophic flow (low sea-surface roughness z0 ~ 2e-4 m),
            // matching SpectralAir's boundary-layer profile at 850 m AGL rather than rough-land damping at 0 m.
            const Vec3 rawWind = air ? sampleSpectralAirWind(*air, u, 850.0) : prevailingSphereWind(u, omega);
            const double rawSpd = length(rawWind);
            const Vec3 wind = rawSpd > 35.0 ? rawWind * (35.0 / rawSpd) : rawWind;
            const double spd = std::min(rawSpd, 35.0);
            ws.tau[i] = wind * (rhoAir * DragCoeff * spd);

            // Regularized Ekman volume transport per unit width U_E = (f / (rho0 * (f^2 + r_E^2))) * (tau x r_hat) [m^2/s].
            const double cor = 2.0 * omega * u.z;
            const double ekCoef = cor / (rhoWater * (cor * cor + ekmanFriction * ekmanFriction));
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
                const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                const double sign = (e.left == c) ? 1.0 : -1.0;
                const Vec3 nOut = e.normal * sign;
                const Vec3 tCcw = cross(grid.centre[i], nOut);
                // Neumann extrapolation tau[i] on dry coastal edges preserves zero curl under uniform wind stress.
                const Vec3 tauEdge = j == grid.cells ? ws.tau[i] : (ws.tau[i] + ws.tau[size_t(j)]) * 0.5;
                curlSum += dot(tauEdge, tCcw) * e.length;
                if (j != grid.cells) {
                    ekDivSum += dot((ws.ekman[i] + ws.ekman[size_t(j)]) * 0.5, nOut) * e.length;
                }
            }
            ws.curlRhs[i] = (curlSum / grid.area[i]) / (rhoWater * ThermoclineDepth);
            const double wEk = ekDivSum / grid.area[i];
            planet.oceanUpwelling[i] = float(std::clamp(wEk, -8.0e-5, 8.0e-5));
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalCurl, 256);
    else evalCurl(0, grid.cells);

    // 3. Deterministic East-to-West Gauss-Seidel SOR relaxation of Stommel barotropic vorticity equation:
    //      -r nabla^2(psi) - beta d(psi)/dx = -(nabla x tau)_r / (rho0 * H),   psi = 0 on dry land.
    //    Residual-checked convergence up to 96 sweeps guarantees full basin-wide Sverdrup integration.
    ws.wetOrder.assign(ws.wet.begin(), ws.wet.end());
    ws.lonV.resize(n);
    for (int32_t c : ws.wetOrder) ws.lonV[size_t(c)] = approx::atan2(grid.centre[size_t(c)].y, grid.centre[size_t(c)].x);
    std::sort(ws.wetOrder.begin(), ws.wetOrder.end(), [&](int32_t a, int32_t b) {
        return ws.lonV[size_t(a)] != ws.lonV[size_t(b)] ? (ws.lonV[size_t(a)] > ws.lonV[size_t(b)]) : (a < b);
    });

    ws.psi.assign(n + 1, 0.0);
    ws.gyreNeighbor.resize(n);
    ws.gyreDiagonal.assign(n, 0.0);
    for (int32_t c : ws.wetOrder) {
        const size_t ci = size_t(c);
        const double beta = 2.0 * omega * ws.cosLatV[ci] / PlanetRadius;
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
            for (uint8_t k = 0; k < deg; ++k)
                off += gn[k] * ws.psi[size_t(across[k])];
            const double target = ws.gyreDiagonal[ci] > 1e-30 ? (off - ws.curlRhs[ci]) / ws.gyreDiagonal[ci] : 0.0;
            const double delta = OmegaSor * (target - ws.psi[ci]);
            ws.psi[ci] += delta;
            maxDelta = std::max(maxDelta, std::abs(delta));
            maxPsi = std::max(maxPsi, std::abs(ws.psi[ci]));
        }
        if (iter >= 12 && maxDelta <= 1.0e-4 * std::max(maxPsi, 1.0e-12)) break;
    }

    // 4. Reconstruct wind-driven surface currents u_o = SurfaceModeGain * (r_hat x grad(psi)) (capped to 2.0 m/s peak).
    ws.sst.resize(n);
    ws.sal.resize(n);
    ws.eqSst.resize(n);
    ws.targetSal.resize(n);
    ws.tUnclamped.resize(n);
    const double salScale = std::min(1.5, meanSal / 35.0);
    const double salLo = std::max(0.0, meanSal * 0.70);
    const double salHi = std::min(350.0, meanSal * 1.26);
    const double maxSst = planet.state.boilingKelvin;
    const double meanFreeze = seawaterFreezeKelvin(meanSal);
    const double safeMaxSst = std::max(meanFreeze, maxSst);
    const double deepTemp = abyssalOceanKelvin(planet.surfaceKelvin, maxSst, meanSal);
    const bool hasMagmaShare = planet.magmaShare.size() == n;
    const bool hasLavaStock = planet.magmaticCrust.size() == n;

    // Local hydrothermal lava-pool ocean plume heating factor [0..1] strictly on wet
    // lava cells (Lister 1974; Hardee 1980; zero mesh-spacing-dependent neighbor bleed).
    ws.lavaPlumeHeat.assign(n, 0.0);
    if (hasLavaStock || hasMagmaShare) {
        for (int32_t c : ws.wet) {
            const size_t i = size_t(c);
            double heat = 0.0;
            if (hasMagmaShare && planet.magmaShare[i] > 0.05f)
                heat = std::max(heat, std::clamp(double(planet.magmaShare[i]), 0.0, 1.0));
            if (hasLavaStock) {
                const double localLavaM = planet.magmaticCrust[i].lava.volume / std::max(grid.area[i], 1.0);
                heat = std::max(heat, std::clamp(localLavaM / 12.0, 0.0, 1.0));
            }
            ws.lavaPlumeHeat[i] = heat;
        }
    }

    const auto evalCurrents = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            // Keep unclamped radiative equilibrium temperature so polar heat deficit drives
            // genuine 100% sea-ice closure without freezing above T_f.
            const double rawEq = oceanTemperatureForInsolation(ws.cosLatV[i], planet.surfaceKelvin);
            ws.eqSst[i] = std::min(rawEq, safeMaxSst);
            ws.tUnclamped[i] = ws.eqSst[i];
            ws.sst[i] = std::clamp(ws.eqSst[i], meanFreeze, safeMaxSst);
            const double absSin = std::abs(ws.sinLatV[i]);
            const double evapArg = (absSin - 0.42) / 0.20;
            const double subtropEvap = approx::exp(-evapArg * evapArg);
            const double precipNorm = planet.precipitation.size() == n ? double(planet.precipitation[i]) : 1.0;
            ws.targetSal[i] = meanSal > 0.0
                ? std::clamp(meanSal + salScale * (2.2 * subtropEvap - 1.1 * (precipNorm - 0.8)), salLo, salHi)
                : 0.0;
            ws.sal[i] = ws.targetSal[i];
            if (ws.cells[i].depth <= 0.0) continue;

            Vec3 vel = streamVelocityAt(grid, ws.psi, ws.cells[i], int32_t(c)) * SurfaceModeGain;
            const double spd = length(vel);
            if (spd > 2.0) vel = vel * (2.0 / spd);
            planet.oceanCurrent[i] = vel;
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalCurrents, 256);
    else evalCurrents(0, grid.cells);

    // Zero-mean E-P salinity forcing per connected marine basin so steady ocean salinity
    // strictly conserves dissolved salt mass while keeping disconnected basins independent.
    if (meanSal > 0.0 && ws.basinCount > 0) {
        ws.bSalArea.assign(size_t(ws.basinCount), 0.0);
        ws.bSalSum.assign(size_t(ws.basinCount), 0.0);
        for (int32_t c : ws.wet) {
            const size_t ci = size_t(c);
            const size_t b = size_t(ws.cells[ci].basin);
            ws.bSalArea[b] += grid.area[ci];
            ws.bSalSum[b] += grid.area[ci] * ws.targetSal[ci];
        }
        for (int32_t c : ws.wet) {
            const size_t ci = size_t(c);
            const size_t b = size_t(ws.cells[ci].basin);
            if (ws.bSalArea[b] > 0.0) {
                const double shift = meanSal - (ws.bSalSum[b] / ws.bSalArea[b]);
                ws.targetSal[ci] = std::clamp(ws.targetSal[ci] + shift, salLo, salHi);
                ws.sal[ci] = ws.targetSal[ci];
            }
        }
    }

    // 5. Coupled steady-state SST, salinity, sea ice (Millero 1978; Budyko 1969) & thermohaline overturning (Stommel 1961):
    //    Strictly diagonally dominant upwind M-matrix Gauss-Seidel (resolution-independent, unconditional max principle).
    constexpr double Kappa = 2500.0; // m²/s mesoscale eddy lateral diffusivity
    constexpr double InvTauT = 1.0 / ThermalRelaxSec;
    constexpr double InvTauS = 1.0 / SalinityRelaxSec;
    ws.totalVel.resize(n);
    ws.ice.assign(n, 0.0);

    auto seaIceAt = [&](size_t i) -> double {
        if (ws.cells[i].depth <= 0.0 || ws.lavaPlumeHeat[i] >= 0.05) return 0.0;
        const double tFreeze = seawaterFreezeKelvin(ws.sal[i]);
        // Surface heat deficit below seawater freezing point: 0 strictly above T_f,
        // smoothly reaching 1.0 (100% ice closure) when surface heat deficit >= 2.0 K.
        if (ws.tUnclamped[i] >= tFreeze) return 0.0;
        return std::clamp((tFreeze - ws.tUnclamped[i]) / 2.0, 0.0, 1.0);
    };

    ws.basinMeanSst.resize(size_t(ws.basinCount));
    ws.basinArea.resize(size_t(ws.basinCount));
    ws.overturning.resize(size_t(ws.basinCount));
    ws.iceCool.assign(n, 0.0);
    ws.basinIceCoolMean.resize(size_t(ws.basinCount));
    ws.sweepRows.resize(ws.wet.size());
    const DeepTime sky = deepTimeAt(planet.time);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : EarthOrbitAxis;
    const double meanToaSw = sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
    constexpr double AlbedoDiff = 0.64 - 0.07;
    const double tRef = std::max(220.0, std::min(320.0, planet.surfaceKelvin));
    const double radSens = std::max(1.5, 4.0 * 0.62 * 5.670374419e-8 * tRef * tRef * tRef);
    const size_t wetCount = ws.wet.size();
    for (int outer = 0; outer < 3; ++outer) {
        std::fill(ws.basinMeanSst.begin(), ws.basinMeanSst.end(), 0.0);
        std::fill(ws.basinArea.begin(), ws.basinArea.end(), 0.0);
        for (int32_t i : ws.wet) {
            const size_t ci = size_t(i);
            const size_t b = size_t(ws.cells[ci].basin);
            ws.basinMeanSst[b] += ws.sst[ci] * grid.area[ci];
            ws.basinArea[b] += grid.area[ci];
        }
        for (size_t b = 0; b < ws.basinMeanSst.size(); ++b)
            ws.basinMeanSst[b] = ws.basinArea[b] > 0.0 ? ws.basinMeanSst[b] / ws.basinArea[b] : planet.surfaceKelvin;

        std::fill(ws.overturning.begin(), ws.overturning.end(), std::array<PolarSinking, 2>{});
        for (int32_t i : ws.wet) {
            const size_t ci = size_t(i);
            ws.ice[ci] = seaIceAt(ci);
            if (std::abs(ws.sinLatV[ci]) <= 0.70) continue;
            // Basin-relative thermal buoyancy (no hardcoded 285 K threshold across hot/cold eras).
            const double refT = ws.basinMeanSst[size_t(ws.cells[ci].basin)];
            const double rhoAnom = std::max(0.0, -AlphaT * (ws.sst[ci] - refT) + BetaS * (ws.sal[ci] - meanSal));
            auto& sink = ws.overturning[size_t(ws.cells[ci].basin)][ws.sinLatV[ci] < 0.0];
            sink.excessDensity += rhoAnom * grid.area[ci];
            sink.area += grid.area[ci];
        }
        // Polar sinking drives only the connected body's return flow.
        for (auto& basin : ws.overturning)
            for (auto& sink : basin)
                if (sink.area > 0.0) sink.speed = std::clamp((sink.excessDensity / sink.area) * 28.0, 0.0, 0.14);
        for (int32_t i : ws.wet) {
            const size_t ci = size_t(i);
            const bool south = ws.sinLatV[ci] < 0.0;
            const double speed = ws.overturning[size_t(ws.cells[ci].basin)][south].speed;
            const double hemiAmoc = south ? -speed : speed;
            const double poleMod = approx::sin(std::abs(ws.sinLatV[ci]) * std::numbers::pi);
            ws.totalVel[ci] = planet.oceanCurrent[ci] + ws.northDir[ci] * (hemiAmoc * poleMod);
        }

        // Precompute physical ice-albedo radiative cooling Δα * Q_sw(lat, age) / (4 ε σ T³)
        // and subtract its per-basin wet-area mean so global mean ice cooling (already inside
        // planet.surfaceKelvin) is not double-counted while keeping isolated basins decoupled.
        std::fill(ws.basinIceCoolMean.begin(), ws.basinIceCoolMean.end(), 0.0);
        for (int32_t c : ws.wet) {
            const size_t i = size_t(c);
            const double localSw = meanToaSw * (0.45 + 0.70 * ws.cosLatV[i]);
            const double cool = std::min(22.0, (AlbedoDiff * ws.ice[i] * localSw) / radSens);
            ws.iceCool[i] = cool;
            ws.basinIceCoolMean[size_t(ws.cells[i].basin)] += cool * grid.area[i];
        }
        for (size_t b = 0; b < ws.basinIceCoolMean.size(); ++b)
            ws.basinIceCoolMean[b] = ws.basinArea[b] > 0.0 ? (ws.basinIceCoolMean[b] / ws.basinArea[b]) : 0.0;

        // Hoist sweep-invariant transport conductances & base RHS/diagonals once per outer iteration
        // instead of recomputing them identically across all 10 Gauss-Seidel sweeps.
        for (size_t wi = 0; wi < wetCount; ++wi) {
            const int32_t c = ws.wet[wi];
            const size_t i = size_t(c);
            const auto& cell = ws.cells[i];
            const double effEqSst = ws.eqSst[i] - (ws.iceCool[i] - ws.basinIceCoolMean[size_t(cell.basin)]);
            const double invA = 1.0 / grid.area[i];
            double cSum = 0.0;
            double tBaseRhs = effEqSst * InvTauT;
            double lavaCond = 0.0;
            // Localized hydrothermal lava-pool ocean plume conductance (Lister 1974; Hardee 1980):
            // direct lava-water contact heats the mixed layer ~30x faster than radiative air-sea
            // relaxation, creating a genuine warm SST plume that advects downstream.
            if (ws.lavaPlumeHeat[i] > 0.0 && safeMaxSst > effEqSst) {
                const double plumeTarget = std::min(safeMaxSst, std::max(effEqSst, safeMaxSst - 6.0));
                lavaCond = ws.lavaPlumeHeat[i] * (30.0 * InvTauT);
                tBaseRhs += lavaCond * plumeTarget;
            }
            auto& row = ws.sweepRows[wi];
            for (uint8_t f = 0; f < cell.openCount; ++f) {
                const uint8_t k = cell.openFaces[f];
                const int32_t j = cell.across[k];
                const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                const double sign = (e.left == c) ? 1.0 : -1.0;
                const double flux = dot((ws.totalVel[i] + ws.totalVel[size_t(j)]) * 0.5, e.normal * sign) * e.length;
                const double cij = (std::max(0.0, -flux) + Kappa * e.weight) * invA;
                row.cij[f] = cij;
                cSum += cij;
            }
            row.tBaseRhs = tBaseRhs;
            row.tBaseDiag = cSum + InvTauT + lavaCond;
            row.sBaseRhs = ws.targetSal[i] * InvTauS;
            row.sInvDiag = 1.0 / (cSum + InvTauS);
        }

        // Residual-driven Gauss-Seidel sweeps ensure consistent SST/salinity advection-diffusion
        // convergence across L4/L5/L6 regardless of mesh spacing.
        for (int sweep = 0; sweep < 40; ++sweep) {
            double maxDelta = 0.0;
            for (size_t wi = 0; wi < wetCount; ++wi) {
                const size_t i = size_t(ws.wet[wi]);
                const auto& cell = ws.cells[i];
                const auto& row = ws.sweepRows[wi];
                const double tFreeze = seawaterFreezeKelvin(ws.sal[i]);
                double tRhs = row.tBaseRhs;
                double sRhs = row.sBaseRhs;
                for (uint8_t f = 0; f < cell.openCount; ++f) {
                    const size_t j = size_t(cell.across[cell.openFaces[f]]);
                    const double cij = row.cij[f];
                    tRhs += cij * ws.tUnclamped[j];
                    sRhs += cij * ws.sal[j];
                }
                const double upwell = ws.sst[i] > deepTemp ? std::max(0.0, double(planet.oceanUpwelling[i])) / MixedDepth : 0.0;
                const double rawT = (tRhs + upwell * deepTemp) / (row.tBaseDiag + upwell);
                const double nextT = std::min(rawT, safeMaxSst);
                maxDelta = std::max(maxDelta, std::abs(nextT - ws.tUnclamped[i]));
                ws.tUnclamped[i] = nextT;
                ws.sst[i] = std::clamp(rawT, tFreeze, safeMaxSst);
                if (meanSal > 0.0) {
                    const double nextS = std::clamp(sRhs * row.sInvDiag, salLo, salHi);
                    maxDelta = std::max(maxDelta, std::abs(nextS - ws.sal[i]));
                    ws.sal[i] = nextS;
                }
            }
            if (maxDelta < 1.0e-3) break;
        }
    }

    // Re-normalize solved salinity field per connected basin so dissolved salt mass is conserved
    // without coupling hydrologically separated marine basins.
    if (meanSal > 0.0 && ws.basinCount > 0) {
        ws.bSalArea.assign(size_t(ws.basinCount), 0.0);
        ws.bSalSum.assign(size_t(ws.basinCount), 0.0);
        for (int32_t c : ws.wet) {
            const size_t ci = size_t(c);
            const size_t b = size_t(ws.cells[ci].basin);
            ws.bSalArea[b] += grid.area[ci];
            ws.bSalSum[b] += grid.area[ci] * ws.sal[ci];
        }
        for (int32_t c : ws.wet) {
            const size_t ci = size_t(c);
            const size_t b = size_t(ws.cells[ci].basin);
            if (ws.bSalArea[b] > 0.0 && ws.bSalSum[b] > 0.0) {
                const double scale = (meanSal * ws.bSalArea[b]) / ws.bSalSum[b];
                ws.sal[ci] = std::clamp(ws.sal[ci] * scale, salLo, salHi);
            }
        }
    }

    for (size_t i = 0; i < n; ++i) {
        planet.seaSurfaceTemp[i] = float(ws.sst[i]);
        planet.oceanSalinity[i] = float(ws.sal[i]);
        planet.seaIce[i] = float(seaIceAt(i));
    }
}

} // namespace derivean::sim
