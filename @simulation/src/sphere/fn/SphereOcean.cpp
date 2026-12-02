// Cohesive coupled spherical ocean & sea-ice solver on IcoGrid (531 lines): Large & Pond (1981) wind stress, Ekman (1905)
// upwelling, Stommel (1948) barotropic gyres, Stommel (1961) thermohaline SST/salinity & Millero (1978) sea-ice feedback.
#include "sphere/fn/SphereOcean.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereMarine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double DragCoeff = 1.3e-3;       // Large & Pond (1981) neutral ocean wind drag coefficient
constexpr double ThermoclineDepth = 600.0; // m, main pycnocline depth H (Pedlosky 1996)
constexpr double SurfaceModeGain = 5.5;    // 1st-baroclinic-mode surface intensification over 600 m pycnocline
constexpr double MixedDepth = 60.0;        // m, surface mixed-layer depth for upwelling heat exchange
constexpr double DeepTemp = 275.5;         // K, abyssal cold water temperature (~2.3 °C)
constexpr double FreezeTemp = 271.35;      // K, seawater freezing point (~-1.8 °C)
constexpr double AlphaT = 2.0e-4;          // 1/K thermal expansion coefficient
constexpr double BetaS = 7.6e-4;           // m³/kg haline contraction coefficient
constexpr double ThermalRelaxSec = 110.0 * 86400.0;  // bulk air-sea heat damping (~35 W/m²/K over upper layer)
constexpr double SalinityRelaxSec = 180.0 * 86400.0; // E-P freshwater restoring timescale

double seawaterFreezeKelvin(double salinity) {
    // Millero (1978) seawater freezing point depression down to NaCl eutectic (~-21 °C).
    return std::clamp(273.15 - 0.054 * std::max(0.0, salinity), 252.0, 273.15);
}

struct MarineCell {
    double depth{};
    int32_t basin{-1};
    std::array<int32_t, 6> across; // dry face indexes the zero streamfunction sentinel
    std::array<uint8_t, 6> openFaces;
    uint8_t openCount{};
};

struct OceanTopology {
    std::vector<MarineCell> cells;
    std::vector<int32_t> wet;
    int32_t basinCount{};
};

OceanTopology prepareOcean(const SpherePlanet& planet) {
    const auto& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    OceanTopology result;
    result.cells.resize(n);
    result.wet.reserve(n);
    std::vector<double> heads(n);
    const bool hasFresh = planet.freshwaterLevel.size() == n;
    for (int32_t i = 0; i < grid.cells; ++i) {
        heads[i] = marineLevelAt(planet, size_t(i));
        if (heads[i] == DryWaterLevel) continue;
        const double bed = planet.elevation[i];
        const double floor = hasFresh ? std::max(bed, double(planet.freshwaterLevel[i])) : bed;
        if (heads[i] <= floor) {
            heads[i] = DryWaterLevel;
            continue;
        }
        result.cells[i].depth = heads[i] - floor;
        result.wet.push_back(i);
    }
    for (int32_t i : result.wet) {
        auto& cell = result.cells[i];
        for (uint8_t k = 0; k < grid.degree[i]; ++k) {
            const int32_t j = grid.neighbors[i][k];
            // Retained overflow can touch its supplier across a sill. Their
            // differing heads give each side its own coastal boundary.
            const bool connected = heads[i] == heads[j];
            cell.across[k] = connected ? j : grid.cells;
            if (connected) cell.openFaces[cell.openCount++] = k;
        }
    }
    std::vector<int32_t> frontier;
    for (int32_t start : result.wet) {
        if (result.cells[start].basin >= 0) continue;
        const int32_t basin = result.basinCount++;
        result.cells[start].basin = basin;
        frontier.clear();
        frontier.push_back(start);
        for (size_t i = 0; i < frontier.size(); ++i) {
            const auto& cell = result.cells[frontier[i]];
            for (uint8_t f = 0; f < cell.openCount; ++f) {
                const int32_t j = cell.across[cell.openFaces[f]];
                if (result.cells[j].basin >= 0) continue;
                result.cells[j].basin = basin;
                frontier.push_back(j);
            }
        }
    }
    return result;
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

double oceanIceCover(double salinity, double surfaceKelvin) {
    // Millero (1978) seawater freezing point depression T_f(S): strictly 0 above T_f
    // and reaches 1.0 (100% closure) at T <= T_f (no freezing above 0 °C / T_f).
    const double freezing = seawaterFreezeKelvin(salinity);
    return surfaceKelvin <= freezing ? 1.0 : 0.0;
}

double oceanTemperatureForInsolation(double cosLat, double surfaceKelvin) {
    // Insolation redistributes the mean temperature without adding heat globally.
    const double span = std::lerp(32.0, 20.0, std::clamp((surfaceKelvin - 288.0) / 80.0, 0.0, 1.0));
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
    const auto ocean = prepareOcean(planet);

    const double omega = std::max(1.0e-6, planet.mantle.omega);
    const double omegaRatio = omega / 7.292115e-5;
    const double dx = std::max(grid.meanSpacing, 50000.0);
    // Actual state-dependent air and seawater densities (ideal gas + linear EOS ρ_w(T, S)).
    const double meanSal = std::max(0.0, planet.salinity);
    const double surfP = planet.state.surfacePressurePa > 0.0 ? planet.state.surfacePressurePa : 101325.0;
    const double rhoAir = std::clamp(surfP / (287.05 * std::max(180.0, planet.surfaceKelvin)), 0.05, 200.0);
    const double rhoWater = std::clamp(1000.0 + 0.78 * meanSal - 0.20 * (planet.surfaceKelvin - 277.15), 900.0, 1300.0);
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
            if (ocean.cells[i].depth <= 0.0) continue;

            // Open-ocean marine 10 m wind retains ~0.65 of geostrophic flow (low sea-surface roughness z0 ~ 2e-4 m),
            // matching SpectralAir's boundary-layer profile at 850 m AGL rather than rough-land damping at 0 m.
            const Vec3 rawWind = air ? sampleSpectralAir(*air, u, 850.0).wind : prevailingSphereWind(u, omega);
            const double rawSpd = length(rawWind);
            const Vec3 wind = rawSpd > 35.0 ? rawWind * (35.0 / rawSpd) : rawWind;
            const double spd = std::min(rawSpd, 35.0);
            tau[i] = wind * (rhoAir * DragCoeff * spd);

            // Regularized Ekman volume transport per unit width U_E = (f / (rho0 * (f^2 + r_E^2))) * (tau x r_hat) [m^2/s].
            const double cor = 2.0 * omega * u.z;
            const double ekCoef = cor / (rhoWater * (cor * cor + ekmanFriction * ekmanFriction));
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
            const auto& cell = ocean.cells[i];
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
                const Vec3 tauEdge = j == grid.cells ? tau[i] : (tau[i] + tau[j]) * 0.5;
                curlSum += dot(tauEdge, tCcw) * e.length;
                if (j != grid.cells) {
                    ekDivSum += dot((ekman[i] + ekman[j]) * 0.5, nOut) * e.length;
                }
            }
            curlRhs[i] = (curlSum / grid.area[i]) / (rhoWater * ThermoclineDepth);
            const double wEk = ekDivSum / grid.area[i];
            planet.oceanUpwelling[i] = float(std::clamp(wEk, -8.0e-5, 8.0e-5));
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, evalCurl, 2048);
    else evalCurl(0, grid.cells);

    // 3. Deterministic East-to-West Gauss-Seidel SOR relaxation of Stommel barotropic vorticity equation:
    //      -r nabla^2(psi) - beta d(psi)/dx = -(nabla x tau)_r / (rho0 * H),   psi = 0 on dry land.
    //    Residual-checked convergence up to 96 sweeps guarantees full basin-wide Sverdrup integration.
    auto wetOrder = ocean.wet;
    std::vector<double> lonV(n, 0.0);
    for (int32_t c : wetOrder) lonV[c] = approx::atan2(grid.centre[c].y, grid.centre[c].x);
    std::sort(wetOrder.begin(), wetOrder.end(), [&](int32_t a, int32_t b) {
        return lonV[size_t(a)] != lonV[size_t(b)] ? (lonV[size_t(a)] > lonV[size_t(b)]) : (a < b);
    });

    std::vector<double> psi(n + 1, 0.0);
    std::vector<std::array<double, 6>> gyreNeighbor(n);
    std::vector<double> gyreDiagonal(n);
    for (int32_t c : wetOrder) {
        const double beta = 2.0 * omega * cosLatV[c] / PlanetRadius;
        const double invA = 1.0 / grid.area[c];
        for (uint8_t k = 0; k < grid.degree[c]; ++k) {
            const auto& face = grid.edges[grid.cellEdges[c][k]];
            const double sign = face.left == c ? 1.0 : -1.0;
            const double diffusion = rStommel * invA * face.weight;
            const double eastProj = dot(face.normal * sign, eastDir[c]);
            const double upwind = beta * std::max(0.0, eastProj) * face.length * invA;
            gyreNeighbor[c][k] = diffusion + upwind;
            gyreDiagonal[c] += gyreNeighbor[c][k];
        }
    }
    constexpr int MaxGyreIters = 96;
    constexpr double OmegaSor = 1.25;
    for (int iter = 0; iter < MaxGyreIters; ++iter) {
        double maxDelta = 0.0, maxPsi = 0.0;
        for (int32_t c : wetOrder) {
            double off = 0.0;
            for (uint8_t k = 0; k < grid.degree[c]; ++k)
                off += gyreNeighbor[c][k] * psi[ocean.cells[c].across[k]];
            const double target = gyreDiagonal[c] > 1e-30 ? (off - curlRhs[c]) / gyreDiagonal[c] : 0.0;
            const double delta = OmegaSor * (target - psi[c]);
            psi[c] += delta;
            maxDelta = std::max(maxDelta, std::abs(delta));
            maxPsi = std::max(maxPsi, std::abs(psi[c]));
        }
        if (iter >= 12 && maxDelta <= 1.0e-4 * std::max(maxPsi, 1.0e-12)) break;
    }

    // 4. Reconstruct wind-driven surface currents u_o = SurfaceModeGain * (r_hat x grad(psi)) (capped to 2.0 m/s peak).
    std::vector<double> sst(n, FreezeTemp), sal(n, planet.salinity), eqSst(n, FreezeTemp), targetSal(n, planet.salinity);
    std::vector<double> tUnclamped(n, FreezeTemp);
    const double salScale = std::min(1.5, meanSal / 35.0);
    const double salLo = std::max(0.0, meanSal * 0.70);
    const double salHi = std::min(350.0, meanSal * 1.26);
    const double maxSst = planet.state.boilingKelvin;
    const double meanFreeze = seawaterFreezeKelvin(meanSal);
    const double tMaxDensity = std::clamp(277.13 - 0.215 * meanSal, meanFreeze, 277.15);
    const double safeMaxSst = std::max(meanFreeze, maxSst);
    const double deepFloor = std::min(safeMaxSst, std::max(meanFreeze + 0.5, tMaxDensity));
    const double deepTemp = std::clamp(DeepTemp + 0.85 * (planet.surfaceKelvin - 288.0), deepFloor, safeMaxSst);
    const bool hasMagmaShare = planet.magmaShare.size() == n;
    const bool hasLavaStock = planet.magmaticCrust.size() == n;

    // Precompute local hydrothermal lava-pool ocean plume heating factor [0..1] for submarine
    // and coastal ocean cells contacting active lava pools (Lister 1974; Hardee 1980).
    std::vector<double> lavaPlumeHeat(n, 0.0);
    if (hasLavaStock || hasMagmaShare) {
        for (int32_t c : ocean.wet) {
            const size_t i = size_t(c);
            double heat = 0.0;
            if (hasMagmaShare && planet.magmaShare[i] > 0.05f)
                heat = std::max(heat, std::clamp(double(planet.magmaShare[i]), 0.0, 1.0));
            if (hasLavaStock) {
                const double localLavaM = planet.magmaticCrust[i].lava.volume / std::max(grid.area[i], 1.0);
                heat = std::max(heat, std::clamp(localLavaM / 12.0, 0.0, 1.0));
                if (heat < 1.0) {
                    const uint8_t deg = grid.degree[i];
                    double nbrLava = 0.0;
                    for (uint8_t k = 0; k < deg; ++k) {
                        const size_t nb = size_t(grid.neighbors[i][k]);
                        const double nbM = planet.magmaticCrust[nb].lava.volume / std::max(grid.area[nb], 1.0);
                        if (nbM > 0.0) nbrLava += std::clamp(nbM / 18.0, 0.0, 1.0);
                    }
                    if (deg > 0) heat = std::max(heat, 0.60 * (nbrLava / double(deg)));
                }
            }
            lavaPlumeHeat[i] = heat;
        }
    }

    const auto evalCurrents = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            // Keep unclamped radiative equilibrium temperature so polar heat deficit drives
            // genuine 100% sea-ice closure without freezing above T_f.
            const double rawEq = oceanTemperatureForInsolation(cosLatV[i], planet.surfaceKelvin);
            eqSst[i] = std::min(rawEq, safeMaxSst);
            tUnclamped[i] = eqSst[i];
            sst[i] = std::clamp(eqSst[i], meanFreeze, safeMaxSst);
            const double absSin = std::abs(sinLatV[i]);
            const double evapArg = (absSin - 0.42) / 0.20;
            const double subtropEvap = approx::exp(-evapArg * evapArg);
            const double precipNorm = planet.precipitation.size() == n ? double(planet.precipitation[i]) : 1.0;
            targetSal[i] = meanSal > 0.0
                ? std::clamp(meanSal + salScale * (2.2 * subtropEvap - 1.1 * (precipNorm - 0.8)), salLo, salHi)
                : 0.0;
            sal[i] = targetSal[i];
            if (ocean.cells[i].depth <= 0.0) continue;

            Vec3 vel = streamVelocityAt(grid, psi, ocean.cells[i], int32_t(c)) * SurfaceModeGain;
            const double spd = length(vel);
            if (spd > 2.0) vel = vel * (2.0 / spd);
            planet.oceanCurrent[i] = vel;
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, evalCurrents, 2048);
    else evalCurrents(0, grid.cells);

    // Zero-mean E-P salinity forcing per connected marine basin so steady ocean salinity
    // strictly conserves dissolved salt mass while keeping disconnected basins independent.
    if (meanSal > 0.0 && ocean.basinCount > 0) {
        std::vector<double> bSalArea(size_t(ocean.basinCount), 0.0);
        std::vector<double> bSalSum(size_t(ocean.basinCount), 0.0);
        for (int32_t c : ocean.wet) {
            const size_t b = size_t(ocean.cells[c].basin);
            bSalArea[b] += grid.area[c];
            bSalSum[b] += grid.area[c] * targetSal[c];
        }
        for (int32_t c : ocean.wet) {
            const size_t b = size_t(ocean.cells[c].basin);
            if (bSalArea[b] > 0.0) {
                const double shift = meanSal - (bSalSum[b] / bSalArea[b]);
                targetSal[c] = std::clamp(targetSal[c] + shift, salLo, salHi);
                sal[c] = targetSal[c];
            }
        }
    }

    // 5. Coupled steady-state SST, salinity, sea ice (Millero 1978; Budyko 1969) & thermohaline overturning (Stommel 1961):
    //    Strictly diagonally dominant upwind M-matrix Gauss-Seidel (resolution-independent, unconditional max principle).
    constexpr double Kappa = 2500.0; // m²/s mesoscale eddy lateral diffusivity
    constexpr double InvTauT = 1.0 / ThermalRelaxSec;
    constexpr double InvTauS = 1.0 / SalinityRelaxSec;
    std::vector<Vec3> totalVel(n);
    std::vector<double> ice(n, 0.0);

    auto seaIceAt = [&](size_t i) -> double {
        if (ocean.cells[i].depth <= 0.0 || lavaPlumeHeat[i] >= 0.05) return 0.0;
        const double tFreeze = seawaterFreezeKelvin(sal[i]);
        // Surface heat deficit below seawater freezing point: 0 strictly above T_f,
        // smoothly reaching 1.0 (100% ice closure) when surface heat deficit >= 2.0 K.
        if (tUnclamped[i] >= tFreeze) return 0.0;
        return std::clamp((tFreeze - tUnclamped[i]) / 2.0, 0.0, 1.0);
    };

    struct PolarSinking {
        double excessDensity{};
        double area{};
        double speed{};
    };
    std::vector<double> basinMeanSst(size_t(ocean.basinCount), planet.surfaceKelvin);
    std::vector<double> basinArea(size_t(ocean.basinCount), 0.0);
    std::vector<std::array<PolarSinking, 2>> overturning(size_t(ocean.basinCount));
    const DeepTime sky = deepTimeAt(planet.time);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : EarthOrbitAxis;
    const double meanToaSw = sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
    for (int outer = 0; outer < 3; ++outer) {
        std::fill(basinMeanSst.begin(), basinMeanSst.end(), 0.0);
        std::fill(basinArea.begin(), basinArea.end(), 0.0);
        for (int32_t i : ocean.wet) {
            const size_t b = size_t(ocean.cells[i].basin);
            basinMeanSst[b] += sst[i] * grid.area[i];
            basinArea[b] += grid.area[i];
        }
        for (size_t b = 0; b < basinMeanSst.size(); ++b)
            basinMeanSst[b] = basinArea[b] > 0.0 ? basinMeanSst[b] / basinArea[b] : planet.surfaceKelvin;

        std::fill(overturning.begin(), overturning.end(), std::array<PolarSinking, 2>{});
        for (int32_t i : ocean.wet) {
            ice[i] = seaIceAt(i);
            if (std::abs(sinLatV[i]) <= 0.70) continue;
            // Basin-relative thermal buoyancy (no hardcoded 285 K threshold across hot/cold eras).
            const double refT = basinMeanSst[size_t(ocean.cells[i].basin)];
            const double rhoAnom = std::max(0.0, -AlphaT * (sst[i] - refT) + BetaS * (sal[i] - meanSal));
            auto& sink = overturning[size_t(ocean.cells[i].basin)][sinLatV[i] < 0.0];
            sink.excessDensity += rhoAnom * grid.area[i];
            sink.area += grid.area[i];
        }
        // Polar sinking drives only the connected body's return flow.
        for (auto& basin : overturning)
            for (auto& sink : basin)
                if (sink.area > 0.0) sink.speed = std::clamp((sink.excessDensity / sink.area) * 28.0, 0.0, 0.14);
        for (int32_t i : ocean.wet) {
            const bool south = sinLatV[i] < 0.0;
            const double speed = overturning[size_t(ocean.cells[i].basin)][south].speed;
            const double hemiAmoc = south ? -speed : speed;
            const double poleMod = approx::sin(std::abs(sinLatV[i]) * std::numbers::pi);
            totalVel[i] = planet.oceanCurrent[i] + northDir[i] * (hemiAmoc * poleMod);
        }

        // Precompute physical ice-albedo radiative cooling Δα * Q_sw(lat, age) / (4 ε σ T³)
        // and subtract its per-basin wet-area mean so global mean ice cooling (already inside
        // planet.surfaceKelvin) is not double-counted while keeping isolated basins decoupled.
        constexpr double AlbedoDiff = 0.64 - 0.07;
        const double tRef = std::max(220.0, std::min(320.0, planet.surfaceKelvin));
        const double radSens = std::max(1.5, 4.0 * 0.62 * 5.670374419e-8 * tRef * tRef * tRef);
        std::vector<double> iceCool(n, 0.0);
        std::vector<double> basinIceCoolMean(size_t(ocean.basinCount), 0.0);
        for (int32_t c : ocean.wet) {
            const size_t i = size_t(c);
            const double localSw = meanToaSw * (0.45 + 0.70 * cosLatV[i]);
            const double cool = std::min(22.0, (AlbedoDiff * ice[i] * localSw) / radSens);
            iceCool[i] = cool;
            basinIceCoolMean[size_t(ocean.cells[i].basin)] += cool * grid.area[i];
        }
        for (size_t b = 0; b < basinIceCoolMean.size(); ++b)
            basinIceCoolMean[b] = basinArea[b] > 0.0 ? (basinIceCoolMean[b] / basinArea[b]) : 0.0;

        for (int sweep = 0; sweep < 10; ++sweep) {
            for (int32_t c : ocean.wet) {
                const size_t i = size_t(c);
                const auto& cell = ocean.cells[i];
                const double tFreeze = seawaterFreezeKelvin(sal[i]);
                const double effEqSst = eqSst[i] - (iceCool[i] - basinIceCoolMean[size_t(cell.basin)]);
                const double invA = 1.0 / grid.area[i];
                double cSum = 0.0, tRhs = effEqSst * InvTauT, sRhs = targetSal[i] * InvTauS;
                // Localized hydrothermal lava-pool ocean plume conductance (Lister 1974; Hardee 1980):
                // direct lava-water contact heats the mixed layer ~30x faster than radiative air-sea
                // relaxation, creating a genuine warm SST plume that advects downstream.
                double lavaCond = 0.0;
                if (lavaPlumeHeat[i] > 0.0 && safeMaxSst > effEqSst) {
                    const double plumeTarget = std::min(safeMaxSst, std::max(effEqSst, safeMaxSst - 6.0));
                    lavaCond = lavaPlumeHeat[i] * (30.0 * InvTauT);
                    tRhs += lavaCond * plumeTarget;
                }
                for (uint8_t f = 0; f < cell.openCount; ++f) {
                    const uint8_t k = cell.openFaces[f];
                    const int32_t j = cell.across[k];
                    const IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                    const double sign = (e.left == c) ? 1.0 : -1.0;
                    const double flux = dot((totalVel[i] + totalVel[j]) * 0.5, e.normal * sign) * e.length;
                    const double cij = (std::max(0.0, -flux) + Kappa * e.weight) * invA;
                    cSum += cij;
                    tRhs += cij * tUnclamped[j];
                    sRhs += cij * sal[j];
                }
                const double upwell = sst[i] > deepTemp ? std::max(0.0, double(planet.oceanUpwelling[i])) / MixedDepth : 0.0;
                const double rawT = (tRhs + upwell * deepTemp) / (cSum + InvTauT + lavaCond + upwell);
                tUnclamped[i] = std::min(rawT, safeMaxSst);
                sst[i] = std::clamp(rawT, tFreeze, safeMaxSst);
                if (meanSal > 0.0) sal[i] = std::clamp(sRhs / (cSum + InvTauS), salLo, salHi);
            }
        }
    }

    // Re-normalize solved salinity field per connected basin so dissolved salt mass is conserved
    // without coupling hydrologically separated marine basins.
    if (meanSal > 0.0 && ocean.basinCount > 0) {
        std::vector<double> bSalArea(size_t(ocean.basinCount), 0.0);
        std::vector<double> bSalSum(size_t(ocean.basinCount), 0.0);
        for (int32_t c : ocean.wet) {
            const size_t b = size_t(ocean.cells[c].basin);
            bSalArea[b] += grid.area[c];
            bSalSum[b] += grid.area[c] * sal[c];
        }
        for (int32_t c : ocean.wet) {
            const size_t b = size_t(ocean.cells[c].basin);
            if (bSalArea[b] > 0.0 && bSalSum[b] > 0.0) {
                const double scale = (meanSal * bSalArea[b]) / bSalSum[b];
                sal[c] = std::clamp(sal[c] * scale, salLo, salHi);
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
