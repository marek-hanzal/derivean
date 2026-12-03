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

void accumulateBasinSalinity(const grid::IcoGrid& grid, OceanWorkspace& ws, const std::vector<double>& field) {
    ws.bSalArea.assign(size_t(ws.basinCount), 0.0);
    ws.bSalSum.assign(size_t(ws.basinCount), 0.0);
    for (int32_t c : ws.wet) {
        const size_t ci = size_t(c), b = size_t(ws.cells[ci].basin);
        ws.bSalArea[b] += grid.area[ci];
        ws.bSalSum[b] += grid.area[ci] * field[ci];
    }
}

} // namespace

void solveOceanThermalSalt(planet::Planet& planet, OceanWorkspace& ws, double meanSal, double rhoWater,
                           core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    ws.sst.resize(n);
    ws.sal.resize(n);
    ws.eqSst.resize(n);
    ws.targetSal.resize(n);
    ws.tUnclamped.resize(n);
    const double salScale = std::min(1.5, meanSal / 35.0);
    const double salLo = std::max(0.0, meanSal * 0.70);
    const double salHi = std::min(350.0, meanSal * 1.26);
    const double maxSst = planet.state.boilingKelvin;
    const double meanFreeze = radiation::seawaterFreezeKelvin(meanSal);
    const double safeMaxSst = std::max(meanFreeze, maxSst);
    const double deepTemp = abyssalOceanKelvin(planet.climate.surfaceKelvin, maxSst, meanSal);
    const bool hasMagmaShare = planet.crust.magmaShare.size() == n;
    const bool hasLavaStock = planet.crust.magmaticCrust.size() == n;

    // Local hydrothermal lava-pool ocean plume heating factor [0..1] strictly on wet
    // lava cells (Lister 1974; Hardee 1980; zero mesh-spacing-dependent neighbor bleed).
    ws.lavaPlumeHeat.assign(n, 0.0);
    if (hasLavaStock || hasMagmaShare) {
        for (int32_t c : ws.wet) {
            const size_t i = size_t(c);
            double heat = 0.0;
            if (hasMagmaShare && planet.crust.magmaShare[i] > 0.05f)
                heat = std::max(heat, std::clamp(double(planet.crust.magmaShare[i]), 0.0, 1.0));
            if (hasLavaStock)
                heat = std::max(heat, std::clamp((planet.crust.magmaticCrust[i].lava.volume / std::max(grid.area[i], 1.0)) / LavaQuenchSkinM, 0.0, 1.0));
            ws.lavaPlumeHeat[i] = heat;
        }
    }

    const auto evalInit = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            ws.eqSst[i] = std::min(oceanTemperatureForInsolation(ws.cosLatV[i], planet.climate.surfaceKelvin), safeMaxSst);
            ws.tUnclamped[i] = ws.eqSst[i];
            ws.sst[i] = std::clamp(ws.eqSst[i], meanFreeze, safeMaxSst);
            const double evapArg = (std::abs(ws.sinLatV[i]) - 0.42) / 0.20;
            const double subtropEvap = core::approx::exp(-evapArg * evapArg);
            const double precipNorm = planet.climate.precipitation.size() == n ? double(planet.climate.precipitation[i]) : 1.0;
            ws.targetSal[i] = meanSal > 0.0
                ? std::clamp(meanSal + salScale * (2.2 * subtropEvap - 1.1 * (precipNorm - 0.8)), salLo, salHi) : 0.0;
            ws.sal[i] = ws.targetSal[i];
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalInit, 256);
    else evalInit(0, grid.cells);

    // Zero-mean E-P salinity forcing per connected marine basin so steady ocean salinity
    // strictly conserves dissolved salt mass while keeping disconnected basins independent.
    if (meanSal > 0.0 && ws.basinCount > 0) {
        accumulateBasinSalinity(grid, ws, ws.targetSal);
        for (int32_t c : ws.wet) {
            const size_t ci = size_t(c), b = size_t(ws.cells[ci].basin);
            if (ws.bSalArea[b] > 0.0) {
                ws.targetSal[ci] = std::clamp(ws.targetSal[ci] + (meanSal - ws.bSalSum[b] / ws.bSalArea[b]), salLo, salHi);
                ws.sal[ci] = ws.targetSal[ci];
            }
        }
    }

    // Coupled steady-state SST, salinity, sea ice (Millero 1978; Budyko 1969) & thermohaline overturning (Stommel 1961):
    // Strictly diagonally dominant upwind M-matrix Gauss-Seidel (resolution-independent, unconditional max principle).
    constexpr double Kappa = 2500.0; // m²/s mesoscale eddy lateral diffusivity
    constexpr double InvTauT = 1.0 / ThermalRelaxSec;
    constexpr double InvTauS = 1.0 / SalinityRelaxSec;
    ws.totalVel.resize(n);
    ws.ice.assign(n, 0.0);

    auto seaIceAt = [&](size_t i) -> double {
        if (ws.cells[i].depth <= 0.0 || ws.lavaPlumeHeat[i] >= 0.05) return 0.0;
        const double tFreeze = radiation::seawaterFreezeKelvin(ws.sal[i]);
        if (ws.tUnclamped[i] >= tFreeze) return 0.0;
        return std::clamp((tFreeze - ws.tUnclamped[i]) / 2.0, 0.0, 1.0);
    };

    const size_t nBasins = size_t(ws.basinCount);
    ws.basinMeanSst.resize(nBasins);
    ws.basinArea.resize(nBasins);
    ws.overturning.resize(nBasins);
    ws.iceCool.assign(n, 0.0);
    ws.basinIceCoolMean.resize(nBasins);
    ws.sweepRows.resize(ws.wet.size());
    const astronomy::DeepTime sky = astronomy::deepTimeAt(planet.time);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : astronomy::EarthOrbitAxis;
    const double meanToaSw = sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
    constexpr double AlbedoDiff = 0.64 - 0.07; // sea-ice vs open-ocean albedo contrast (Budyko 1969; Stephens et al. 2015)
    constexpr double EffectiveEmissivity = 0.614; // (255 K / 288 K)^4 effective OLR emissivity (Stephens et al. 2012)
    const double tRef = std::clamp(planet.climate.surfaceKelvin, 220.0, 320.0);
    const double radSens = std::max(1.5, 4.0 * EffectiveEmissivity * radiation::StefanBoltzmann * tRef * tRef * tRef);
    const double mixedLayerHeatCapJm2K = rhoWater * LiquidWaterHeatCapacityJkgK * MixedDepth;
    const size_t wetCount = ws.wet.size();
    for (int outer = 0; outer < 3; ++outer) {
        std::fill(ws.basinMeanSst.begin(), ws.basinMeanSst.end(), 0.0);
        std::fill(ws.basinArea.begin(), ws.basinArea.end(), 0.0);
        for (int32_t i : ws.wet) {
            const size_t ci = size_t(i), b = size_t(ws.cells[ci].basin);
            ws.basinMeanSst[b] += ws.sst[ci] * grid.area[ci];
            ws.basinArea[b] += grid.area[ci];
        }
        for (size_t b = 0; b < nBasins; ++b)
            ws.basinMeanSst[b] = ws.basinArea[b] > 0.0 ? ws.basinMeanSst[b] / ws.basinArea[b] : planet.climate.surfaceKelvin;

        std::fill(ws.overturning.begin(), ws.overturning.end(), std::array<PolarSinking, 2>{});
        for (int32_t i : ws.wet) {
            const size_t ci = size_t(i);
            ws.ice[ci] = seaIceAt(ci);
            if (std::abs(ws.sinLatV[ci]) <= 0.70) continue;
            const double basinRefT = ws.basinMeanSst[size_t(ws.cells[ci].basin)];
            const double rhoAnom = std::max(0.0, -AlphaT * (ws.sst[ci] - basinRefT) + BetaS * (ws.sal[ci] - meanSal));
            auto& sink = ws.overturning[size_t(ws.cells[ci].basin)][ws.sinLatV[ci] < 0.0];
            sink.excessDensity += rhoAnom * grid.area[ci];
            sink.area += grid.area[ci];
        }
        for (auto& basin : ws.overturning)
            for (auto& sink : basin)
                if (sink.area > 0.0) sink.speed = std::clamp((sink.excessDensity / sink.area) * 28.0, 0.0, 0.14);
        for (int32_t i : ws.wet) {
            const size_t ci = size_t(i);
            const bool south = ws.sinLatV[ci] < 0.0;
            const double speed = ws.overturning[size_t(ws.cells[ci].basin)][south].speed;
            const double poleMod = core::approx::sin(std::abs(ws.sinLatV[ci]) * std::numbers::pi);
            ws.totalVel[ci] = planet.ocean.oceanCurrent[ci] + ws.northDir[ci] * ((south ? -speed : speed) * poleMod);
        }

        std::fill(ws.basinIceCoolMean.begin(), ws.basinIceCoolMean.end(), 0.0);
        for (int32_t c : ws.wet) {
            const size_t i = size_t(c);
            const double localSw = meanToaSw * (1.0 - 0.482 * (1.5 * ws.sinLatV[i] * ws.sinLatV[i] - 0.5));
            const double cool = std::min(22.0, (AlbedoDiff * ws.ice[i] * localSw) / radSens);
            ws.iceCool[i] = cool;
            ws.basinIceCoolMean[size_t(ws.cells[i].basin)] += cool * grid.area[i];
        }
        for (size_t b = 0; b < nBasins; ++b)
            ws.basinIceCoolMean[b] = ws.basinArea[b] > 0.0 ? (ws.basinIceCoolMean[b] / ws.basinArea[b]) : 0.0;

        for (size_t wi = 0; wi < wetCount; ++wi) {
            const int32_t c = ws.wet[wi];
            const size_t i = size_t(c);
            const auto& cell = ws.cells[i];
            const double effEqSst = ws.eqSst[i] - (ws.iceCool[i] - ws.basinIceCoolMean[size_t(cell.basin)]);
            const double invA = 1.0 / grid.area[i];
            double cSum = 0.0;
            double tBaseRhs = effEqSst * InvTauT;
            if (ws.lavaPlumeHeat[i] > 0.0 && safeMaxSst > effEqSst)
                tBaseRhs += (ws.lavaPlumeHeat[i] * HydrothermalLavaFluxWm2) / mixedLayerHeatCapJm2K;
            auto& row = ws.sweepRows[wi];
            for (uint8_t f = 0; f < cell.openCount; ++f) {
                const uint8_t k = cell.openFaces[f];
                const int32_t j = cell.across[k];
                const grid::IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
                const double sign = (e.left == c) ? 1.0 : -1.0;
                const double flux = dot((ws.totalVel[i] + ws.totalVel[size_t(j)]) * 0.5, e.normal * sign) * e.length;
                const double cij = (std::max(0.0, -flux) + Kappa * e.weight) * invA;
                row.cij[f] = cij;
                cSum += cij;
            }
            row.tBaseRhs = tBaseRhs;
            row.tBaseDiag = cSum + InvTauT;
            row.sBaseRhs = ws.targetSal[i] * InvTauS;
            row.sInvDiag = 1.0 / (cSum + InvTauS);
        }

        for (int sweep = 0; sweep < 40; ++sweep) {
            double maxDelta = 0.0;
            for (size_t wi = 0; wi < wetCount; ++wi) {
                const size_t i = size_t(ws.wet[wi]);
                const auto& cell = ws.cells[i];
                const auto& row = ws.sweepRows[wi];
                const double tFreeze = radiation::seawaterFreezeKelvin(ws.sal[i]);
                double tRhs = row.tBaseRhs, sRhs = row.sBaseRhs;
                for (uint8_t f = 0; f < cell.openCount; ++f) {
                    const size_t j = size_t(cell.across[cell.openFaces[f]]);
                    tRhs += row.cij[f] * ws.tUnclamped[j];
                    sRhs += row.cij[f] * ws.sal[j];
                }
                const double upwell = ws.sst[i] > deepTemp ? std::max(0.0, double(planet.ocean.oceanUpwelling[i])) / MixedDepth : 0.0;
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

    if (meanSal > 0.0 && ws.basinCount > 0) {
        accumulateBasinSalinity(grid, ws, ws.sal);
        for (int32_t c : ws.wet) {
            const size_t ci = size_t(c), b = size_t(ws.cells[ci].basin);
            if (ws.bSalArea[b] > 0.0 && ws.bSalSum[b] > 0.0)
                ws.sal[ci] = std::clamp(ws.sal[ci] * ((meanSal * ws.bSalArea[b]) / ws.bSalSum[b]), salLo, salHi);
        }
    }
    for (size_t i = 0; i < n; ++i) {
        planet.ocean.seaSurfaceTemp[i] = float(ws.sst[i]);
        planet.ocean.oceanSalinity[i] = float(ws.sal[i]);
        planet.ocean.seaIce[i] = float(seaIceAt(i));
    }
}

} // namespace derivean::ocean
