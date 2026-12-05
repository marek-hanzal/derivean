#include "ocean/fn/OceanInternal.hpp"

#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::ocean {

// Committed-time geological owner for persistent seafloor black shale accumulation
// (Weiss 1970; Demaison & Moore 1980; Jenkyns 2010; Notz & Worster 2009; Rahmstorf 2002;
// Ekman 1905; Large & Pond 1981). Depends strictly on committed geological state and
// never reads transient surface-publication fields.
void depositBlackShale(const BlackShaleDepositInput& input) {
    const grid::IcoGrid& grid = input.grid;
    auto& ocean = input.ocean;
    const size_t n = size_t(grid.cells);
    sanitizeBlackShaleField(ocean, n);

    if (!(input.dtYears > 0.0) || !std::isfinite(input.dtYears) || ocean.surfaceWater <= 0.0 ||
        input.elevation.size() != n ||
        (!ocean.oceanWet.empty() && ocean.oceanWet.size() != n) ||
        (!ocean.marinePoolLevel.empty() && ocean.marinePoolLevel.size() != n)) return;

    static thread_local OceanWorkspace ws;
    prepareMarineBasins(grid, input.elevation, ocean, input.freshwaterLevel, ws);
    if (ws.wet.empty()) return;

    computeFreshwaterRunoffMs(grid, input.riverRunoffM3Yr, input.ablationMeltM3Yr, ws);

    double totalVol = 0.0;
    for (int32_t c : ws.wet) totalVol += grid.area[size_t(c)] * ws.cells[size_t(c)].depth;
    const double meanSal = std::max(0.0, ocean.salinity);
    const double globalSal = (input.ledgerSaltKg >= 0.0 && totalVol > 0.0)
        ? std::clamp(input.ledgerSaltKg / totalVol, 0.0, 350.0)
        : std::clamp(meanSal, 0.0, 350.0);

    const double omega = std::max(1.0e-6, input.omega);
    const double surfP = input.surfacePressurePa > 0.0 ? input.surfacePressurePa : 101325.0;
    const radiation::AirColumnGas airGas = radiation::airColumnGas(input.dryGases);
    const auto airThermo = radiation::airPointThermodynamics(airGas, surfP, std::max(180.0, input.surfaceKelvin), 0.0);
    const double rhoAir = std::clamp(airThermo.densityKgM3, 0.05, 200.0);
    const double rhoWater = seawaterDensityKgM3(input.surfaceKelvin, globalSal);

    constexpr double EkmanFriction = 2.0 * VerticalEddyViscosity / (MixedDepth * MixedDepth);
    constexpr double MaxEkmanUpwell = MixedDepth * EkmanFriction;

    ws.sinLatV.resize(n);
    ws.cosLatV.resize(n);
    ws.ekman.assign(n, geometry::Vec3{});
    ws.sst.assign(n, FreezeTemp);
    ws.tUnclamped.assign(n, FreezeTemp);
    ws.sal.assign(n, 0.0);
    ws.baseTargetSal.assign(n, 0.0);
    ws.targetSal.assign(n, 0.0);
    ws.ice.assign(n, 0.0);
    ws.lavaPlumeHeat.assign(n, 0.0);

    const bool hasPrecip = input.precipitation.size() == n;
    const bool hasMagmaShare = input.magmaShare.size() == n;
    const bool hasLavaStock = input.lavaVolumeM3.size() == n;
    const double sLo = std::max(0.0, globalSal * 0.40);
    const double sHi = std::min(350.0, globalSal * 1.30);
    const double gFreeze = radiation::seawaterFreezeKelvin(globalSal);
    const double gMaxSst = std::max(gFreeze, input.boilingKelvin);
    const double salScale = std::min(1.5, globalSal / 35.0);

    for (int32_t c : ws.wet) {
        const size_t i = size_t(c);
        const geometry::Vec3 u = grid.centre[i];
        ws.sinLatV[i] = u.z;
        ws.cosLatV[i] = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));

        // Prevailing marine wind stress & Ekman transport (Ekman 1905; Large & Pond 1981; Powell et al. 2003).
        const geometry::Vec3 rawWind = prevailingWind(u, omega);
        const double rawSpd = length(rawWind);
        const double spd = std::min(rawSpd, DragSaturationWindMs);
        const double cd = spd <= 11.0 ? 1.2e-3 : (0.49 + 0.065 * std::min(spd, 25.0)) * 1.0e-3;
        const geometry::Vec3 wind = rawSpd > DragSaturationWindMs ? rawWind * (DragSaturationWindMs / rawSpd) : rawWind;
        const geometry::Vec3 tau = wind * (rhoAir * cd * spd);
        const double cor = 2.0 * omega * u.z;
        const double ekCoef = cor / (rhoWater * (cor * cor + EkmanFriction * EkmanFriction));
        ws.ekman[i] = cross(tau, u) * ekCoef;

        double lavaHeat = (hasMagmaShare && input.magmaShare[i] > 0.05f) ? std::clamp(double(input.magmaShare[i]), 0.0, 1.0) : 0.0;
        if (hasLavaStock)
            lavaHeat = std::max(lavaHeat, std::clamp((input.lavaVolumeM3[i] / std::max(grid.area[i], 1.0)) / LavaQuenchSkinM, 0.0, 1.0));
        ws.lavaPlumeHeat[i] = lavaHeat;

        ws.tUnclamped[i] = std::min(oceanTemperatureForInsolation(ws.cosLatV[i], input.surfaceKelvin), gMaxSst);
        ws.sst[i] = std::clamp(ws.tUnclamped[i], gFreeze, gMaxSst);
        ws.ice[i] = (lavaHeat >= 0.05 || ws.tUnclamped[i] >= gFreeze) ? 0.0 : std::clamp((gFreeze - ws.tUnclamped[i]) / 2.0, 0.0, 1.0);

        const double evapArg = (std::abs(ws.sinLatV[i]) - 0.42) / 0.20;
        const double subtropEvap = core::approx::exp(-evapArg * evapArg);
        const double precipNorm = hasPrecip ? double(input.precipitation[i]) : 1.0;
        ws.baseTargetSal[i] = globalSal > 0.0
            ? std::clamp(globalSal + salScale * (2.2 * subtropEvap - 1.1 * (precipNorm - 0.8)), sLo, sHi) : 0.0;
        ws.targetSal[i] = ws.baseTargetSal[i];
    }

    const size_t nBasins = size_t(ws.basinCount);
    ws.basinTargetSal.assign(nBasins, globalSal);
    ws.basinSalLo.assign(nBasins, sLo);
    ws.basinSalHi.assign(nBasins, sHi);
    ws.basinDeepTemp.assign(nBasins, abyssalOceanKelvin(input.surfaceKelvin, input.boilingKelvin, globalSal));

    const double o2Ratio = redoxOxygenRatio(input.dryGases);
    for (size_t b = 0; b < nBasins; ++b) {
        const auto& bWet = ws.basinWet[b];
        if (bWet.empty()) continue;
        updateBasinTargetSalinity(grid, ws, b, false);
        for (int32_t c : bWet) {
            const size_t ci = size_t(c);
            ws.sal[ci] = ws.targetSal[ci];
            const double tFreeze = radiation::seawaterFreezeKelvin(ws.sal[ci]);
            const double maxSst = std::max(tFreeze, input.boilingKelvin);
            ws.sst[ci] = std::clamp(ws.tUnclamped[ci], tFreeze, maxSst);
            ws.ice[ci] = (ws.lavaPlumeHeat[ci] >= 0.05 || ws.tUnclamped[ci] >= tFreeze)
                ? 0.0 : std::clamp((tFreeze - ws.tUnclamped[ci]) / 2.0, 0.0, 1.0);
        }

        const BasinOverturnSummary ov = evaluateBasinOverturning(grid, ws, b, omega);
        const double sBasin = ov.bArea > 0.0 ? (ov.psiTotal / (RefOverturnVelocityMs * ov.bArea)) : 0.0;
        const double tDeep = std::clamp(ws.basinDeepTemp[b], 250.0, 360.0);
        const double o2SolDeep = o2Ratio * core::approx::exp(
            1750.0 * (1.0 / tDeep - 1.0 / DeepTemp) - 0.0063 * (ws.basinTargetSal[b] - TeosRefSalinityKgM3));
        const double respDemand = core::approx::exp(0.0693147 * std::clamp(tDeep - DeepTemp, -10.0, 45.0));

        for (int32_t c : bWet) {
            const size_t ci = size_t(c);
            const auto& cell = ws.cells[ci];
            double ekDivSum = 0.0;
            for (uint8_t f = 0; f < cell.openCount; ++f) {
                const uint8_t k = cell.openFaces[f];
                const size_t j = size_t(cell.across[k]);
                const auto& e = grid.edges[size_t(grid.cellEdges[ci][k])];
                const geometry::Vec3 nOut = e.normal * (e.left == c ? 1.0 : -1.0);
                ekDivSum += dot((ws.ekman[ci] + ws.ekman[j]) * 0.5, nOut) * e.length;
            }
            const double wEk = std::clamp(ekDivSum / grid.area[ci], -MaxEkmanUpwell, MaxEkmanUpwell);
            const size_t h = ws.sinLatV[ci] < 0.0 ? 1u : 0u;
            const double mLat = std::clamp((std::abs(ws.sinLatV[ci]) - 0.74) / 0.12, 0.0, 1.0);
            const double dRho = std::max(0.0, seawaterDensityKgM3(ws.sst[ci], ws.sal[ci]) - ov.rhoSinkRef);
            const double localDownwellMs = ov.polarExcess[h] > 0.0
                ? (ov.psiHem[h] * mLat * dRho / ov.polarExcess[h]) : 0.0;

            const CellRedoxState rx = evaluateCellRedox(
                cell.depth, ws.sst[ci], ws.sal[ci], ws.ice[ci], wEk, localDownwellMs,
                sBasin, o2Ratio, o2SolDeep, respDemand);
            if (ws.sst[ci] < 350.0 && rx.anoxia > 0.0) {
                ocean.blackShaleDepositedM[ci] += float(BlackShaleMaxRateMYr * rx.anoxia * rx.productivity * input.dtYears);
            }
        }
    }
}

} // namespace derivean::ocean
