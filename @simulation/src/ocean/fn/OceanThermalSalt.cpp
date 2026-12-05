#include "ocean/fn/OceanInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::ocean {
namespace {

void prepareBasinSalinityBudgets(const grid::IcoGrid& grid, OceanWorkspace& ws, double meanSal,
                                 double surfaceKelvin, double maxSst) {
    const size_t nBasins = size_t(ws.basinCount);
    ws.basinTargetSal.assign(nBasins, meanSal); ws.basinSalLo.assign(nBasins, 0.0); ws.basinSalHi.assign(nBasins, 0.0);
    ws.basinDeepTemp.assign(nBasins, abyssalOceanKelvin(surfaceKelvin, maxSst, meanSal));
    if (meanSal <= 0.0 || nBasins == 0) return;

    std::vector<double> priorMean(nBasins, meanSal);
    double totalVol = 0.0, totalPriorSalt = 0.0;
    for (size_t b = 0; b < nBasins; ++b) {
        double pVol = 0.0, pSum = 0.0, bVol = 0.0;
        for (int32_t c : ws.basinWet[b]) {
            const size_t ci = size_t(c);
            const double vol = grid.area[ci] * ws.cells[ci].depth;
            bVol += vol;
            if (ws.priorSal[ci] > 0.0) { pVol += vol; pSum += vol * ws.priorSal[ci]; }
        }
        if (pVol > 0.0) priorMean[b] = pSum / pVol;
        totalVol += bVol; totalPriorSalt += bVol * priorMean[b];
    }
    const double globalPrior = totalVol > 0.0 ? (totalPriorSalt / totalVol) : meanSal;
    const double scale = globalPrior > 1.0e-12 ? (meanSal / globalPrior) : 1.0;
    bool uniformPrior = true;
    for (size_t b = 0; b < nBasins; ++b)
        if (std::abs(priorMean[b] - globalPrior) > 1.0e-4 * std::max(1.0, globalPrior)) uniformPrior = false;
    for (size_t b = 0; b < nBasins; ++b) {
        const double bm = (nBasins == 1 || uniformPrior) ? meanSal : std::clamp(priorMean[b] * scale, 0.0, 350.0);
        ws.basinTargetSal[b] = bm; ws.basinSalLo[b] = std::max(0.0, bm * 0.70); ws.basinSalHi[b] = std::min(350.0, bm * 1.26);
        ws.basinDeepTemp[b] = abyssalOceanKelvin(surfaceKelvin, maxSst, bm);
    }
}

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
    ws.eqSst.assign(n, FreezeTemp); ws.targetSal.assign(n, 0.0); ws.tUnclamped.assign(n, FreezeTemp);
    const double maxSst = input.boilingKelvin;
    const double safeMaxSst = std::max(radiation::seawaterFreezeKelvin(meanSal), maxSst);
    prepareBasinSalinityBudgets(grid, ws, meanSal, input.surfaceKelvin, maxSst);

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
            ws.tUnclamped[i] = (input.dtSec > 0.0 && ws.priorSst[i] > 0.0) ? std::min(ws.priorSst[i], bMaxSst) : ws.eqSst[i];
            ws.sst[i] = std::clamp(ws.tUnclamped[i], bFreeze, bMaxSst);
            const double evapArg = (std::abs(ws.sinLatV[i]) - 0.42) / 0.20;
            const double subtropEvap = core::approx::exp(-evapArg * evapArg);
            const double precipNorm = input.precipitation.size() == n ? double(input.precipitation[i]) : 1.0;
            const double salScale = std::min(1.5, bSal / 35.0);
            ws.targetSal[i] = bSal > 0.0
                ? std::clamp(bSal + salScale * (2.2 * subtropEvap - 1.1 * (precipNorm - 0.8)), ws.basinSalLo[b], ws.basinSalHi[b]) : 0.0;
            ws.sal[i] = ws.targetSal[i];
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalInit, 256);
    else evalInit(0, grid.cells);

    for (size_t b = 0; b < nBasins; ++b) {
        if (ws.basinTargetSal[b] <= 0.0) continue;
        double bVol = 0.0, bSum = 0.0;
        for (int32_t c : ws.basinWet[b]) {
            const size_t ci = size_t(c);
            const double vol = grid.area[ci] * ws.cells[ci].depth;
            bVol += vol; bSum += vol * ws.targetSal[ci];
        }
        if (bVol <= 0.0) continue;
        const double shift = ws.basinTargetSal[b] - (bSum / bVol);
        for (int32_t c : ws.basinWet[b]) {
            const size_t ci = size_t(c);
            ws.targetSal[ci] = std::clamp(ws.targetSal[ci] + shift, ws.basinSalLo[b], ws.basinSalHi[b]);
            ws.sal[ci] = ws.targetSal[ci];
        }
    }

    constexpr double InvTauT = 1.0 / ThermalRelaxSec, InvTauS = 1.0 / SalinityRelaxSec;
    const double invDt = input.dtSec > 0.0 ? (1.0 / input.dtSec) : 0.0;
    constexpr double AlbedoDiff = 0.64 - 0.07, EffectiveEmissivity = 0.614;
    ws.totalVel.assign(n, geometry::Vec3{}); ws.ice.assign(n, 0.0); ws.iceCool.assign(n, 0.0); ws.sweepRows.resize(n);
    const astronomy::DeepTime sky = astronomy::deepTimeAt(input.timeYears);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : astronomy::EarthOrbitAxis;
    const double meanToaSw = sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
    const double tRef = std::clamp(input.surfaceKelvin, 220.0, 320.0);
    const double radSens = std::max(1.5, 4.0 * EffectiveEmissivity * radiation::StefanBoltzmann * tRef * tRef * tRef);
    const double mixedLayerHeatCapJm2K = rhoWater * LiquidWaterHeatCapacityJkgK * MixedDepth;

    // Solve each connected basin independently (zero cross-land salt/heat/convergence coupling).
    for (size_t b = 0; b < nBasins; ++b) {
        const auto& bWet = ws.basinWet[b];
        if (bWet.empty()) continue;
        const double bTargetSal = ws.basinTargetSal[b], bSalLo = ws.basinSalLo[b], bSalHi = ws.basinSalHi[b];
        const double bDeepTemp = ws.basinDeepTemp[b];
        const double bSafeMaxSst = std::max(radiation::seawaterFreezeKelvin(bTargetSal), safeMaxSst);
        double bArea = 0.0, bVol = 0.0;
        for (int32_t c : bWet) { bArea += grid.area[size_t(c)]; bVol += grid.area[size_t(c)] * ws.cells[size_t(c)].depth; }

        for (int outer = 0; outer < 3; ++outer) {
            double sstSum = 0.0;
            for (int32_t c : bWet) sstSum += ws.sst[size_t(c)] * grid.area[size_t(c)];
            const double bMeanSst = bArea > 0.0 ? (sstSum / bArea) : input.surfaceKelvin;
            std::array<PolarSinking, 2> sink{};
            for (int32_t c : bWet) {
                const size_t ci = size_t(c);
                ws.ice[ci] = seaIceAtCell(ws, ci);
                if (std::abs(ws.sinLatV[ci]) <= 0.70) continue;
                const double rhoAnom = std::max(0.0, -AlphaT * (ws.sst[ci] - bMeanSst) + BetaS * (ws.sal[ci] - bTargetSal));
                auto& s = sink[ws.sinLatV[ci] < 0.0];
                s.excessDensity += rhoAnom * grid.area[ci];
                s.area += grid.area[ci];
            }
            for (auto& s : sink) if (s.area > 0.0) s.speed = std::clamp((s.excessDensity / s.area) * 28.0, 0.0, 0.14);

            double iceCoolSum = 0.0;
            for (int32_t c : bWet) {
                const size_t i = size_t(c);
                const bool south = ws.sinLatV[i] < 0.0;
                const double poleMod = core::approx::sin(std::abs(ws.sinLatV[i]) * std::numbers::pi);
                ws.totalVel[i] = ocean.oceanCurrent[i] + ws.northDir[i] * ((south ? -sink[south].speed : sink[south].speed) * poleMod);
                const double localSw = meanToaSw * (1.0 - 0.482 * (1.5 * ws.sinLatV[i] * ws.sinLatV[i] - 0.5));
                ws.iceCool[i] = std::min(22.0, (AlbedoDiff * ws.ice[i] * localSw) / radSens);
                iceCoolSum += ws.iceCool[i] * grid.area[i];
            }
            const double bIceCoolMean = bArea > 0.0 ? (iceCoolSum / bArea) : 0.0;

            for (int32_t c : bWet) {
                const size_t i = size_t(c);
                const auto& cell = ws.cells[i];
                const double effEqSst = ws.eqSst[i] - (ws.iceCool[i] - bIceCoolMean);
                const double invA = 1.0 / grid.area[i];
                double cSum = 0.0, tBaseRhs = effEqSst * InvTauT;
                if (ws.lavaPlumeHeat[i] > 0.0 && bSafeMaxSst > effEqSst)
                    tBaseRhs += (ws.lavaPlumeHeat[i] * HydrothermalLavaFluxWm2) / mixedLayerHeatCapJm2K;
                auto& row = ws.sweepRows[i];
                for (uint8_t f = 0; f < cell.openCount; ++f) {
                    const uint8_t k = cell.openFaces[f];
                    const int32_t j = cell.across[k];
                    const grid::IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                    const double flux = dot((ws.totalVel[i] + ws.totalVel[size_t(j)]) * 0.5, e.normal * (e.left == c ? 1.0 : -1.0)) * e.length;
                    const double cij = (std::max(0.0, -flux) + EddyLateralDiffusivity * e.weight) * invA;
                    row.cij[f] = cij;
                    cSum += cij;
                }
                const double tInertia = ws.priorSst[i] > 0.0 ? invDt : 0.0;
                row.tBaseRhs = tBaseRhs + tInertia * ws.priorSst[i];
                row.tBaseDiag = cSum + InvTauT + tInertia;
                row.sBaseRhs = ws.targetSal[i] * InvTauS;
                row.sInvDiag = 1.0 / (cSum + InvTauS);
            }

            for (int sweep = 0; sweep < 40; ++sweep) {
                double maxDelta = 0.0;
                for (int32_t c : bWet) {
                    const size_t i = size_t(c);
                    const auto& cell = ws.cells[i];
                    const auto& row = ws.sweepRows[i];
                    const double tFreeze = radiation::seawaterFreezeKelvin(ws.sal[i]);
                    double tRhs = row.tBaseRhs, sRhs = row.sBaseRhs;
                    for (uint8_t f = 0; f < cell.openCount; ++f) {
                        const size_t j = size_t(cell.across[cell.openFaces[f]]);
                        tRhs += row.cij[f] * ws.tUnclamped[j];
                        sRhs += row.cij[f] * ws.sal[j];
                    }
                    const double upwell = ws.sst[i] > bDeepTemp ? std::max(0.0, double(ocean.oceanUpwelling[i])) / MixedDepth : 0.0;
                    const double rawT = (tRhs + upwell * bDeepTemp) / (row.tBaseDiag + upwell);
                    const double nextT = std::min(rawT, bSafeMaxSst);
                    maxDelta = std::max(maxDelta, std::abs(nextT - ws.tUnclamped[i]));
                    ws.tUnclamped[i] = nextT;
                    ws.sst[i] = std::clamp(rawT, tFreeze, bSafeMaxSst);
                    if (bTargetSal > 0.0) {
                        const double nextS = std::clamp(sRhs * row.sInvDiag, bSalLo, bSalHi);
                        maxDelta = std::max(maxDelta, std::abs(nextS - ws.sal[i]));
                        ws.sal[i] = nextS;
                    }
                }
                if (maxDelta < 1.0e-3) break;
            }
        }
        if (bTargetSal > 0.0 && bVol > 0.0) {
            const double targetSalt = bTargetSal * bVol;
            for (int iter = 0; iter < 8; ++iter) {
                double salSum = 0.0, freeVol = 0.0;
                for (int32_t c : bWet) salSum += grid.area[size_t(c)] * ws.cells[size_t(c)].depth * ws.sal[size_t(c)];
                const double deficit = targetSalt - salSum;
                if (std::abs(deficit) <= 1.0e-14 * targetSalt) break;
                for (int32_t c : bWet)
                    if (deficit > 0.0 ? (ws.sal[size_t(c)] < bSalHi) : (ws.sal[size_t(c)] > bSalLo))
                        freeVol += grid.area[size_t(c)] * ws.cells[size_t(c)].depth;
                if (!(freeVol > 0.0)) break;
                const double dS = deficit / freeVol;
                for (int32_t c : bWet)
                    if (deficit > 0.0 ? (ws.sal[size_t(c)] < bSalHi) : (ws.sal[size_t(c)] > bSalLo))
                        ws.sal[size_t(c)] = std::clamp(ws.sal[size_t(c)] + dS, bSalLo, bSalHi);
            }
        }
    }

    for (size_t i = 0; i < n; ++i) {
        ocean.seaSurfaceTemp[i] = float(ws.sst[i]);
        ocean.oceanSalinity[i] = float(ws.sal[i]);
        ocean.seaIce[i] = float(seaIceAtCell(ws, i));
    }
}

} // namespace derivean::ocean
