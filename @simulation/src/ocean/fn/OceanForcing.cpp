#include "ocean/fn/Ocean.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/OceanInternal.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::ocean {

// Held & Hou (1980), JAS 37(3), Eqs. 16-17: Hadley cell meridional extent
// φ_H = sqrt(5 g H Δ_H / (3 Ω² R_p²)), bounded strictly by physical [0, π/2].
double hadleyLatitudeRad(double omega) {
    constexpr double TroposphereDepthM = 10'000.0;
    constexpr double EquatorPoleDeltaH = 1.0 / 3.0;
    const double w = std::max(1.0e-9, omega);
    const double arg = (5.0 * physics::Gravity * TroposphereDepthM * EquatorPoleDeltaH) /
                       (3.0 * w * w * geometry::PlanetRadius * geometry::PlanetRadius);
    return std::min(0.5 * std::numbers::pi, std::sqrt(arg));
}

OceanWorkspace& oceanWorkspace() {
    static thread_local OceanWorkspace tlsOceanWs;
    return tlsOceanWs;
}

void sanitizeBlackShaleField(OceanState& ocean, size_t n) {
    if (ocean.blackShaleDepositedM.size() == n) {
        for (size_t i = 0; i < n; ++i)
            ocean.blackShaleDepositedM[i] = std::isfinite(ocean.blackShaleDepositedM[i]) ? std::max(0.0f, ocean.blackShaleDepositedM[i]) : 0.0f;
    } else {
        ocean.blackShaleDepositedM.assign(n, 0.0f);
    }
}

void prepareMarineBasins(const grid::IcoGrid& grid, std::span<const float> elevation, const OceanState& ocean,
                         std::span<const double> freshwaterLevel, OceanWorkspace& ws) {
    const size_t n = size_t(grid.cells);
    ws.cells.assign(n, MarineCell{});
    ws.wet.clear();
    ws.wet.reserve(n);
    ws.basinCount = 0;
    ws.heads.resize(n);
    const bool hasFresh = freshwaterLevel.size() == n;
    for (int32_t i = 0; i < grid.cells; ++i) {
        ws.heads[size_t(i)] = marineLevelAt(ocean, elevation, size_t(i));
        if (ws.heads[size_t(i)] == DryWaterLevel) continue;
        const double bed = elevation[size_t(i)];
        const double floor = hasFresh ? std::max(bed, freshwaterLevel[size_t(i)]) : bed;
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
    ws.basinWet.assign(size_t(ws.basinCount), {});
    for (int32_t c : ws.wet) ws.basinWet[size_t(ws.cells[size_t(c)].basin)].push_back(c);
}

void prepareOcean(const OceanSolveInput& input, OceanWorkspace& ws) {
    prepareMarineBasins(input.grid, input.elevation, input.ocean, input.freshwaterLevel, ws);
}

// Analytic three-cell wind (m/s, ECEF tangent): Held & Hou (1980) Eqs. 16-17 Hadley boundary φ_H,
// Peixoto & Oort (1992) Ch. 7 / Young (1999) mean marine wind speed (~9.0 m/s), and Holton &
// Hakim (2012) §5.3 ~15° Ekman cross-isobaric deflection.
geometry::Vec3 prevailingWind(geometry::Vec3 u, double angularSpeed) {
    constexpr double ReferenceMarineWindMs = 9.0;            // Peixoto & Oort (1992) Ch. 7; Young (1999)
    constexpr double EkmanCrossIsobar = 0.25881904510252074; // sin(15°), Holton & Hakim (2012) §5.3
    constexpr double HalfPi = 0.5 * std::numbers::pi;
    const double phiH = std::clamp(hadleyLatitudeRad(angularSpeed), 0.02, HalfPi);
    const double lat = core::approx::asin(std::clamp(u.z, -1.0, 1.0));
    const double absLat = std::abs(lat);
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
    const geometry::SurfaceFrame f = geometry::geographicFrame(u);
    const double phiF = 0.5 * (phiH + HalfPi);
    double phase = 0.0;
    if (absLat <= phiH) phase = HalfPi * (absLat / phiH);
    else if (absLat <= phiF && phiF > phiH) phase = HalfPi + HalfPi * ((absLat - phiH) / (phiF - phiH));
    else phase = std::numbers::pi + HalfPi * std::clamp((absLat - phiF) / std::max(1.0e-6, HalfPi - phiF), 0.0, 1.0);
    const double zonalRaw = phase <= HalfPi ? -core::approx::cos(phase) : -core::approx::sin(2.0 * phase);
    const double uEast = ReferenceMarineWindMs * zonalRaw * std::min(1.0, 2.0 * cosLat);
    const double vNorth = -ReferenceMarineWindMs * EkmanCrossIsobar
        * core::approx::sin(2.0 * phase) * (lat >= 0.0 ? 1.0 : -1.0) * cosLat;
    return f.first * uEast + f.second * vNorth;
}

double abyssalOceanKelvin(double surfaceKelvin, double boilingKelvin, double salinity) {
    const double sal = std::max(0.0, salinity);
    const double meanFreeze = radiation::seawaterFreezeKelvin(sal);
    const double tMaxDensity = std::clamp(277.13 - 0.215 * sal, meanFreeze, 277.15);
    const double safeMax = std::max(meanFreeze, boilingKelvin);
    const double deepFloor = std::min(safeMax, std::max(meanFreeze + 0.5, tMaxDensity));
    return std::clamp(DeepTemp + 0.85 * (surfaceKelvin - 288.0), deepFloor, safeMax);
}

double oceanIceCover(double salinity, double surfaceKelvin) {
    // Millero (1978) seawater freezing point depression T_f(S): strictly 0 above T_f
    // and reaches 1.0 (100% closure) at T <= T_f (no freezing above 0 °C / T_f).
    const double freezing = radiation::seawaterFreezeKelvin(salinity);
    return surfaceKelvin <= freezing ? 1.0 : 0.0;
}

double oceanTemperatureForInsolation(double cosLat, double surfaceKelvin) {
    // North (1975) Table 1 two-mode diffusive EBM: T(φ) = T̄ + T₂ P₂(sin φ), where
    // P₂(sin φ) = ½(3 sin²φ - 1) = 1 - 1.5 cos²φ has identically zero spherical area mean.
    // Meridional diffusivity D(T) = D_dry (1 + RH (L_v / c_p) dq_s/dT) captures moist static
    // energy transport (Flannery 1984; Frierson et al. 2007), anchored to North (1975) Table 1
    // (S₂ = -0.482, B = 1.90 W/(m² K), D(288 K) / B = 0.31) and Stephens et al. (2012) Q(1-α) = 238.2 W/m².
    constexpr double InsolationS2 = -0.482;
    constexpr double AbsorbedSolarWm2 = 238.2;
    constexpr double OlrSlopeB = 1.90;
    constexpr double RefDiffusivity = 0.31 * OlrSlopeB;
    constexpr double RefSurfaceK = 288.0;
    constexpr double RefPressurePa = 101325.0;
    constexpr double RefBoilK = 373.15;
    constexpr double DryAirCp = 1004.6;
    constexpr double VaporGasR = 461.52;
    constexpr double MolarRatioEps = 0.62198;
    constexpr double MeanMarineRH = 0.80; // Peixoto & Oort (1992) Table 12.1

    const auto moistFactor = [=](double tK) {
        const double t = std::clamp(tK, 150.0, RefBoilK);
        const double es = radiation::saturatedWaterPressurePa(t);
        const double lv = radiation::waterVaporisationHeat(t);
        const double qs = (MolarRatioEps * es) / (RefPressurePa + MolarRatioEps * es);
        const double dqsDt = qs * (1.0 - qs) * lv / (VaporGasR * t * t);
        return 1.0 + MeanMarineRH * (lv / DryAirCp) * dqsDt;
    };
    static const double refDryD = RefDiffusivity / moistFactor(RefSurfaceK);
    const double diffD = refDryD * moistFactor(surfaceKelvin);
    const double t2 = (AbsorbedSolarWm2 * InsolationS2) / (6.0 * diffD + OlrSlopeB);
    const double p2 = 1.0 - 1.5 * cosLat * cosLat;
    return surfaceKelvin + t2 * p2;
}

double equilibriumOceanSst(double cosLat, double surfaceKelvin, double boilingKelvin, double salinity) {
    const double freezing = radiation::seawaterFreezeKelvin(salinity);
    const double hi = std::max(freezing, boilingKelvin);
    return std::clamp(oceanTemperatureForInsolation(cosLat, surfaceKelvin), freezing, hi);
}

void solveOcean(const OceanSolveInput& input, std::span<const geometry::Vec3> surfaceWind, core::Workers* workers) {
    const grid::IcoGrid& grid = input.grid;
    auto& ocean = input.ocean;
    const size_t n = size_t(grid.cells);
    auto& ws = oceanWorkspace();
    ws.priorSal.assign(n, 0.0);
    const bool hadPriorSalArray = ocean.oceanSalinity.size() == n;
    if (hadPriorSalArray)
        for (size_t i = 0; i < n; ++i) ws.priorSal[i] = std::max(0.0, double(ocean.oceanSalinity[i]));
    const bool hadSaltMassArray = ocean.saltMassKg.size() == n;
    if (hadSaltMassArray) ws.rawSaltMassKg.assign(ocean.saltMassKg.begin(), ocean.saltMassKg.end());
    const bool hadPrevDepthArray = ocean.prevMarineDepthM.size() == n;
    if (hadPrevDepthArray) ws.rawPrevDepthM.assign(ocean.prevMarineDepthM.begin(), ocean.prevMarineDepthM.end());
    ws.priorSst.assign(n, 0.0);
    if (input.dtSec > 0.0 && ocean.seaSurfaceTemp.size() == n) {
        for (size_t i = 0; i < n; ++i) {
            const double t = double(ocean.seaSurfaceTemp[i]);
            if (std::isfinite(t) && t > 100.0 && (t != double(float(FreezeTemp)) || ws.priorSal[i] > 0.0))
                ws.priorSst[i] = t;
        }
    }

    ocean.oceanCurrent.assign(n, geometry::Vec3{});
    ocean.seaSurfaceTemp.assign(n, float(FreezeTemp));
    ocean.oceanSalinity.assign(n, 0.0f);
    ocean.oceanUpwelling.assign(n, 0.0f);
    ocean.seaIce.assign(n, 0.0f);
    ocean.overturningStrength = 0.0f;
    ocean.convergenceFog.assign(n, 0.0f);
    ocean.deepVentilation.assign(n, 0.0f);
    ocean.anoxiaIndex.assign(n, 0.0f);
    // Surface publication never deposits or zeroes persistent seafloor black shale;
    // committed-time geological deposition is owned exclusively by depositBlackShale.
    sanitizeBlackShaleField(ocean, n);
    ocean.barotropicEdgeFluxM3S.assign(grid.edges.size(), 0.0);
    // Preserve dormant evaporite salt mass on dry cells across desiccation/early-return unless
    // caller explicitly cleared oceanSalinity on a previously solved state to force re-init.
    if (!hadSaltMassArray || (!hadPriorSalArray && hadPrevDepthArray)) {
        ocean.saltMassKg.assign(n, 0.0);
    } else {
        for (size_t i = 0; i < n; ++i)
            ocean.saltMassKg[i] = std::isfinite(ws.rawSaltMassKg[i]) ? std::max(0.0, ws.rawSaltMassKg[i]) : 0.0;
    }
    ocean.prevMarineDepthM.assign(n, 0.0);
    ocean.diagnostics = {};

    if (ocean.surfaceWater <= 0.0 || input.elevation.size() != n ||
        (!ocean.oceanWet.empty() && ocean.oceanWet.size() != n) ||
        (!ocean.marinePoolLevel.empty() && ocean.marinePoolLevel.size() != n)) return;

    prepareOcean(input, ws);
    initializePriorSaltMass(input, ws, hadPriorSalArray, hadSaltMassArray, hadPrevDepthArray);

    const double omega = std::max(1.0e-6, input.omega);
    // Actual state-dependent gas-mixture air density and seawater EOS ρ_w(T, S).
    const double meanSal = std::max(0.0, ocean.salinity);
    const double surfP = input.surfacePressurePa > 0.0 ? input.surfacePressurePa : 101325.0;
    const radiation::AirColumnGas airGas = radiation::airColumnGas(input.dryGases);
    const double refT = std::max(180.0, input.surfaceKelvin);
    const auto airThermo = radiation::airPointThermodynamics(airGas, surfP, refT, 0.0);
    const double rhoAir = std::clamp(airThermo.densityKgM3, 0.05, 200.0);
    const double rhoWater = seawaterDensityKgM3(input.surfaceKelvin, meanSal);

    solveOceanGyres(input, ws, surfaceWind, omega, rhoAir, rhoWater, workers);
    solveOceanThermalSalt(input, ws, meanSal, rhoWater, workers);
}

} // namespace derivean::ocean
