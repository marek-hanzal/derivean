#include "ocean/fn/OceanInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::ocean {
namespace {

double seaIceAtCell(const OceanWorkspace& ws, size_t i) {
    if (ws.cells[i].depth <= 0.0 || ws.lavaPlumeHeat[i] >= 0.05) return 0.0;
    const double tFreeze = radiation::seawaterFreezeKelvin(ws.sal[i]);
    return ws.tUnclamped[i] >= tFreeze ? 0.0 : std::clamp((tFreeze - ws.tUnclamped[i]) / 2.0, 0.0, 1.0);
}

} // namespace

void solveOceanThermalSalt(const OceanSolveInput& input, OceanWorkspace& ws, double meanSal, double rhoWater,
                           core::Workers* workers) {
    const grid::IcoGrid& grid = input.grid;
    auto& ocean = input.ocean;
    const size_t n = size_t(grid.cells), nBasins = size_t(ws.basinCount);
    ws.sst.assign(n, FreezeTemp); ws.sal.assign(n, 0.0);
    ws.eqSst.assign(n, FreezeTemp); ws.targetSal.assign(n, 0.0); ws.baseTargetSal.assign(n, 0.0);
    ws.tUnclamped.assign(n, FreezeTemp);
    const double maxSst = input.boilingKelvin;
    const double safeMaxSst = std::max(radiation::seawaterFreezeKelvin(meanSal), maxSst);
    const bool finiteSalt = input.dtSec > 0.0 && ws.hasPriorSal;
    prepareBasinSalinityBudgets(grid, ws, meanSal, input.surfaceKelvin, maxSst, finiteSalt, input.ledgerSaltKg);
    computeFreshwaterRunoffMs(grid, input.riverRunoffM3Yr, input.ablationMeltM3Yr, ws);

    const bool hasMagmaShare = input.magmaShare.size() == n, hasLavaStock = input.lavaVolumeM3.size() == n;
    ws.lavaPlumeHeat.assign(n, 0.0);
    if (hasLavaStock || hasMagmaShare) {
        for (int32_t c : ws.wet) {
            const size_t i = size_t(c);
            double heat = (hasMagmaShare && input.magmaShare[i] > 0.05f) ? std::clamp(double(input.magmaShare[i]), 0.0, 1.0) : 0.0;
            if (hasLavaStock)
                heat = std::max(heat, std::clamp((input.lavaVolumeM3[i] / std::max(grid.area[i], 1.0)) / LavaQuenchSkinM, 0.0, 1.0));
            ws.lavaPlumeHeat[i] = heat;
        }
    }

    const auto evalInit = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            if (ws.cells[i].depth <= 0.0) continue;
            const size_t b = size_t(ws.cells[i].basin);
            const double bSal = ws.basinTargetSal[b];
            const double bFreeze = radiation::seawaterFreezeKelvin(bSal), bMaxSst = std::max(bFreeze, maxSst);
            ws.eqSst[i] = std::min(oceanTemperatureForInsolation(ws.cosLatV[i], input.surfaceKelvin), bMaxSst);
            const double wPriorT = (input.dtSec > 0.0 && ws.priorSst[i] > 0.0)
                ? (ThermalRelaxSec / (ThermalRelaxSec + input.dtSec)) : 0.0;
            const double initT = wPriorT > 0.0 ? (wPriorT * std::min(ws.priorSst[i], bMaxSst) + (1.0 - wPriorT) * ws.eqSst[i]) : ws.eqSst[i];
            ws.tUnclamped[i] = initT;
            ws.sst[i] = std::clamp(ws.tUnclamped[i], bFreeze, bMaxSst);
            const double evapArg = (std::abs(ws.sinLatV[i]) - 0.42) / 0.20;
            const double subtropEvap = core::approx::exp(-evapArg * evapArg);
            const double precipNorm = input.precipitation.size() == n ? double(input.precipitation[i]) : 1.0;
            const double salScale = std::min(1.5, bSal / 35.0);
            ws.baseTargetSal[i] = bSal > 0.0
                ? std::clamp(bSal + salScale * (2.2 * subtropEvap - 1.1 * (precipNorm - 0.8)), ws.basinSalLo[b], ws.basinSalHi[b]) : 0.0;
            ws.targetSal[i] = ws.baseTargetSal[i];
            ws.sal[i] = finiteSalt ? std::clamp(ws.priorSalEff[i], 0.0, 350.0) : ws.targetSal[i];
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalInit, 256);
    else evalInit(0, grid.cells);

    ws.overturnVel.assign(n, geometry::Vec3{}); ws.ice.assign(n, 0.0); ws.iceCool.assign(n, 0.0); ws.sweepRows.resize(n);
    ws.overturnEdgeFluxM3S.assign(grid.edges.size(), 0.0);
    ws.mocUpwellM3S.assign(n, 0.0); ws.mocDownwellM3S.assign(n, 0.0);
    ws.basinOverturnPsiM3S.assign(nBasins, 0.0); ws.cellToLocal.assign(n, -1);

    for (size_t b = 0; b < nBasins; ++b) {
        for (int32_t c : ws.basinWet[b]) ws.ice[size_t(c)] = seaIceAtCell(ws, size_t(c));
        updateBasinTargetSalinity(grid, ws, b, finiteSalt);
        if (!finiteSalt) for (int32_t c : ws.basinWet[b]) ws.sal[size_t(c)] = ws.targetSal[size_t(c)];
    }

    constexpr double InvTauT = 1.0 / ThermalRelaxSec, InvTauS = 1.0 / SalinityRelaxSec;
    const double invDt = input.dtSec > 0.0 ? (1.0 / input.dtSec) : 0.0;
    const double omega = std::max(1.0e-6, input.omega);
    constexpr double AlbedoDiff = 0.64 - 0.07, EffectiveEmissivity = 0.614;
    const astronomy::DeepTime sky = astronomy::deepTimeAt(input.timeYears);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : astronomy::EarthOrbitAxis;
    const double meanToaSw = sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
    const double tRef = std::clamp(input.surfaceKelvin, 220.0, 320.0);
    const double radSens = std::max(1.5, 4.0 * EffectiveEmissivity * radiation::StefanBoltzmann * tRef * tRef * tRef);
    const double waterHeatCapJm3K = rhoWater * LiquidWaterHeatCapacityJkgK;

    // Solve each connected basin independently (zero cross-land salt/heat/overturning coupling).
    for (size_t b = 0; b < nBasins; ++b) {
        const auto& bWet = ws.basinWet[b];
        if (bWet.empty()) continue;
        const double bTargetSal = ws.basinTargetSal[b], bDeepTemp = ws.basinDeepTemp[b];
        const double bSafeMaxSst = std::max(radiation::seawaterFreezeKelvin(bTargetSal), safeMaxSst);
        const bool solveSalt = (bTargetSal > 0.0) || (ws.basinTargetDissolved[b] > 0.0);
        const double sLo = finiteSalt ? 0.0 : ws.basinSalLo[b], sHi = finiteSalt ? 350.0 : ws.basinSalHi[b];
        double bArea = 0.0, bVol = 0.0;
        for (int32_t c : bWet) { bArea += grid.area[size_t(c)]; bVol += grid.area[size_t(c)] * ws.cells[size_t(c)].depth; }

        for (int outer = 0; outer < 12; ++outer) {
            for (int32_t c : bWet) ws.ice[size_t(c)] = seaIceAtCell(ws, size_t(c));
            updateBasinTargetSalinity(grid, ws, b, finiteSalt);
            solveBasinOverturningFlow(grid, ws, b, omega, outer > 0);

            double iceCoolSum = 0.0;
            for (int32_t c : bWet) {
                const size_t i = size_t(c);
                const double localSw = meanToaSw * (1.0 - 0.482 * (1.5 * ws.sinLatV[i] * ws.sinLatV[i] - 0.5));
                ws.iceCool[i] = std::min(22.0, (AlbedoDiff * ws.ice[i] * localSw) / radSens);
                iceCoolSum += ws.iceCool[i] * grid.area[i];
            }
            const double bIceCoolMean = bArea > 0.0 ? (iceCoolSum / bArea) : 0.0;

            for (int32_t c : bWet) {
                const size_t i = size_t(c);
                const auto& cell = ws.cells[i];
                const double effEqSst = ws.eqSst[i] - (ws.iceCool[i] - bIceCoolMean);
                const double invA = 1.0 / grid.area[i], invV = invA / cell.depth;
                const double effMixedDepth = std::min(MixedDepth, std::max(MinMixedDepthM, cell.depth));
                const double invVmix = invA / effMixedDepth;
                const double localInvTauT = InvTauT * (MixedDepth / effMixedDepth);
                double tOutSum = ws.mocDownwellM3S[i] * invVmix, sOutSum = ws.mocDownwellM3S[i] * invV;
                double tBaseRhs = effEqSst * localInvTauT;
                if (ws.lavaPlumeHeat[i] > 0.0 && bSafeMaxSst > effEqSst)
                    tBaseRhs += (ws.lavaPlumeHeat[i] * HydrothermalLavaFluxWm2) / (waterHeatCapJm3K * effMixedDepth);
                auto& row = ws.sweepRows[i];
                constexpr double BaroMixedFrac = (MixedDepth * SurfaceModeGain) / ThermoclineDepth;
                for (uint8_t f = 0; f < cell.openCount; ++f) {
                    const uint8_t k = cell.openFaces[f];
                    const int32_t j = cell.across[k];
                    const size_t eIdx = size_t(grid.cellEdges[i][k]);
                    const grid::IcoEdge& e = grid.edges[eIdx];
                    const double sign = e.left == c ? 1.0 : -1.0;
                    const double qBaro = ocean.barotropicEdgeFluxM3S[eIdx] * sign;
                    const double qMoc = ws.overturnEdgeFluxM3S[eIdx] * sign;
                    const double nbMixDepth = std::min(MixedDepth, std::max(MinMixedDepthM, ws.cells[size_t(j)].depth));
                    const double edgeMixDepth = 0.5 * (effMixedDepth + nbMixDepth);
                    // Equal-and-opposite upwind surface heat & salt fluxes + adiabatic abyssal return
                    // conserve global basin heat and salt identically (< 1e-12; Campin et al. 2004).
                    const double qHeat = qBaro * BaroMixedFrac + qMoc;
                    const double qSalt = qBaro + qMoc;
                    const double diffHeatM3S = EddyLateralDiffusivity * edgeMixDepth * e.weight;
                    row.cij[f] = (std::max(0.0, -qHeat) + diffHeatM3S) * invVmix;
                    tOutSum += (std::max(0.0, qHeat) + diffHeatM3S) * invVmix;
                    const double diffM3S = EddyLateralDiffusivity * (0.5 * (cell.depth + ws.cells[size_t(j)].depth)) * e.weight;
                    row.sij[f] = (std::max(0.0, -qSalt) + diffM3S) * invV;
                    sOutSum += (std::max(0.0, qSalt) + diffM3S) * invV;
                }
                const double tInertia = ws.priorSst[i] > 0.0 ? invDt : 0.0;
                row.tBaseRhs = tBaseRhs + tInertia * ws.priorSst[i];
                row.tBaseDiag = tOutSum + localInvTauT + tInertia;
                const double sInertia = finiteSalt ? invDt : 0.0;
                row.sBaseRhs = ws.targetSal[i] * InvTauS + sInertia * std::clamp(ws.priorSalEff[i], 0.0, 350.0);
                row.sInvDiag = 1.0 / (sOutSum + InvTauS + sInertia);
            }

            const bool tightTol = bWet.size() <= 256 || input.dtSec > 0.0;
            const double sweepTol = tightTol ? 1.0e-13 : 1.0e-6;
            const int maxSweeps = tightTol ? 200 : 80;
            double outerDelta = 0.0;
            for (int sweep = 0; sweep < maxSweeps; ++sweep) {
                double downSum = 0.0, downTSum = 0.0, downSSum = 0.0;
                for (int32_t c : bWet) {
                    const size_t ci = size_t(c);
                    const double w = ws.mocDownwellM3S[ci];
                    if (w > 0.0) { downSum += w; downTSum += w * ws.tUnclamped[ci]; downSSum += w * ws.sal[ci]; }
                }
                const double tReturn = downSum > 0.0 ? (downTSum / downSum) : bDeepTemp;
                const double sReturn = downSum > 0.0 ? (downSSum / downSum) : bTargetSal;
                double maxDelta = 0.0;
                for (int32_t c : bWet) {
                    const size_t i = size_t(c);
                    const auto& cell = ws.cells[i];
                    const auto& row = ws.sweepRows[i];
                    const double tFreeze = radiation::seawaterFreezeKelvin(ws.sal[i]);
                    const double effMixedDepth = std::min(MixedDepth, std::max(MinMixedDepthM, cell.depth));
                    const double invVmix = 1.0 / (grid.area[i] * effMixedDepth);
                    const double invV = 1.0 / (grid.area[i] * cell.depth);
                    double tRhs = row.tBaseRhs + ws.mocUpwellM3S[i] * invVmix * tReturn;
                    double sRhs = row.sBaseRhs + ws.mocUpwellM3S[i] * invV * sReturn;
                    for (uint8_t f = 0; f < cell.openCount; ++f) {
                        const size_t j = size_t(cell.across[cell.openFaces[f]]);
                        tRhs += row.cij[f] * ws.tUnclamped[j];
                        sRhs += row.sij[f] * ws.sal[j];
                    }
                    const double upwell = ws.sst[i] > bDeepTemp ? std::max(0.0, double(ocean.oceanUpwelling[i])) / effMixedDepth : 0.0;
                    const double rawT = (tRhs + upwell * bDeepTemp) / (row.tBaseDiag + upwell);
                    const double nextT = std::min(rawT, bSafeMaxSst);
                    maxDelta = std::max(maxDelta, std::abs(nextT - ws.tUnclamped[i]));
                    ws.tUnclamped[i] = nextT;
                    ws.sst[i] = std::clamp(rawT, tFreeze, bSafeMaxSst);
                    if (solveSalt) {
                        const double nextS = std::clamp(sRhs * row.sInvDiag, sLo, sHi);
                        maxDelta = std::max(maxDelta, std::abs(nextS - ws.sal[i]));
                        ws.sal[i] = nextS;
                    }
                }
                if (sweep == 0) outerDelta = maxDelta;
                if (maxDelta < sweepTol) break;
            }
            if (outer >= 3 && outerDelta < 1.0e-4) break;
        }
        if (solveSalt && bVol > 0.0) closeBasinSalinityMass(grid, ws, b, ws.basinTargetDissolved[b], sLo, sHi);
    }

    for (size_t i = 0; i < n; ++i) ws.ice[i] = seaIceAtCell(ws, i);
    finalizeOceanDiagnosticsAndRedox(input, ws);
    for (size_t i = 0; i < n; ++i) {
        ocean.seaSurfaceTemp[i] = float(ws.sst[i]);
        ocean.seaIce[i] = float(ws.ice[i]);
        if (ws.cells[i].depth > 0.0) {
            const double vol = grid.area[i] * ws.cells[i].depth;
            double dissKg = vol * ws.sal[i], evapKg = ws.priorEvaporiteKg[i];
            if (evapKg > 0.0 && ws.sal[i] < 350.0) {
                const double redissolve = std::min(evapKg, std::max(0.0, 350.0 * vol - dissKg));
                dissKg += redissolve; evapKg -= redissolve;
                ws.sal[i] = std::min(350.0, dissKg / vol);
            }
            ocean.oceanSalinity[i] = float(ws.sal[i]);
            ocean.saltMassKg[i] = dissKg + evapKg;
            ocean.prevMarineDepthM[i] = ws.cells[i].depth;
        } else {
            ocean.oceanSalinity[i] = 0.0f;
            ocean.saltMassKg[i] = ws.priorSaltMassKg[i];
            ocean.prevMarineDepthM[i] = 0.0;
        }
    }
}

} // namespace derivean::ocean
