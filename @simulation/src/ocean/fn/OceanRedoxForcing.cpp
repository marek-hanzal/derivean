#include "ocean/fn/OceanInternal.hpp"

#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::ocean {
namespace {

constexpr double SecPerYear = 365.25 * 86400.0;

} // namespace

void computeFreshwaterRunoffMs(const OceanSolveInput& input, OceanWorkspace& ws) {
    const grid::IcoGrid& grid = input.grid;
    const size_t n = size_t(grid.cells);
    ws.freshwaterFluxMs.assign(n, 0.0);
    auto addSpan = [&](std::span<const double> src) {
        if (src.size() != n) return;
        for (size_t i = 0; i < n; ++i) {
            const double q = src[i];
            if (!(q > 0.0) || !std::isfinite(q)) continue;
            if (ws.cells[i].depth > 0.0) {
                ws.freshwaterFluxMs[i] += q / (SecPerYear * grid.area[i]);
            } else {
                int wetNb = 0;
                const uint8_t deg = grid.degree[i];
                for (uint8_t k = 0; k < deg; ++k)
                    if (ws.cells[size_t(grid.neighbors[i][k])].depth > 0.0) ++wetNb;
                if (wetNb <= 0) continue;
                const double share = q / double(wetNb);
                for (uint8_t k = 0; k < deg; ++k) {
                    const size_t j = size_t(grid.neighbors[i][k]);
                    if (ws.cells[j].depth > 0.0) ws.freshwaterFluxMs[j] += share / (SecPerYear * grid.area[j]);
                }
            }
        }
    };
    addSpan(input.riverRunoffM3Yr);
    addSpan(input.ablationMeltM3Yr);
}

void updateBasinTargetSalinity(const grid::IcoGrid& grid, OceanWorkspace& ws, size_t basin, bool finiteSalt) {
    const auto& bWet = ws.basinWet[basin];
    const double bSal = ws.basinTargetSal[basin];
    if (bWet.empty() || bSal <= 0.0) return;
    const double sLo = finiteSalt ? 0.0 : ws.basinSalLo[basin];
    const double sHi = finiteSalt ? 350.0 : ws.basinSalHi[basin];
    for (int32_t c : bWet) {
        const size_t ci = size_t(c);
        const double effMix = std::min(MixedDepth, std::max(MinMixedDepthM, ws.cells[ci].depth));
        // Sea-ice brine rejection into the underlying mixed layer (Notz & Worster 2009).
        const double brineAnom = std::min(0.15 * bSal,
            bSal * (1.0 - SeaIceSaltRetention) * (0.90 * SeaIceEffectiveDepthM * ws.ice[ci]) / effMix);
        // Polar/coastal freshwater dilution from river runoff and glacial meltwater pulses (Rahmstorf 2002).
        const double hHalo = std::min(PolarHaloclineDepthM, effMix);
        const double fwArg = std::min(20.0, (ws.freshwaterFluxMs[ci] * FreshwaterResidenceSec) / hHalo);
        const double fwDilution = fwArg > 0.0 ? (bSal * core::approx::expm1(-fwArg)) : 0.0;
        ws.targetSal[ci] = std::clamp(ws.baseTargetSal[ci] + brineAnom + fwDilution, sLo, sHi);
    }
    // Volume-weighted zero-sum closure keeps target basin dissolved salt strictly invariant (Campin et al. 2004).
    for (int pass = 0; pass < 2; ++pass) {
        double bVol = 0.0, bSum = 0.0;
        for (int32_t c : bWet) {
            const double vol = grid.area[size_t(c)] * ws.cells[size_t(c)].depth;
            bVol += vol; bSum += vol * ws.targetSal[size_t(c)];
        }
        if (!(bVol > 0.0)) break;
        const double shift = bSal - (bSum / bVol);
        for (int32_t c : bWet) ws.targetSal[size_t(c)] = std::clamp(ws.targetSal[size_t(c)] + shift, sLo, sHi);
    }
}

void finalizeOceanDiagnosticsAndRedox(const OceanSolveInput& input, OceanWorkspace& ws) {
    const grid::IcoGrid& grid = input.grid;
    auto& ocean = input.ocean;
    double totalPsi = 0.0, totalArea = 0.0;
    for (size_t b = 0; b < size_t(ws.basinCount); ++b) {
        totalPsi += ws.basinOverturnPsiM3S[b];
        for (int32_t c : ws.basinWet[b]) totalArea += grid.area[size_t(c)];
    }
    ocean.overturningStrength = totalArea > 0.0
        ? float(std::clamp(totalPsi / (RefOverturnVelocityMs * totalArea), 0.0, 2.0)) : 0.0f;

    for (int32_t c : ws.wet) {
        const size_t ci = size_t(c);
        geometry::Vec3 v = ocean.oceanCurrent[ci] + ws.overturnVel[ci];
        const double spd = length(v);
        if (spd > 2.0) v = v * (2.0 / spd);
        ocean.oceanCurrent[ci] = v;
    }
    const double o2Ratio = (input.dryGases.oxygenWeightPa > 0.0 || input.dryGases.carbonWeightPa > 0.0)
        ? std::clamp(input.dryGases.oxygenWeightPa / 21'000.0, 0.0, 2.0) : 1.0;
    const double dtYr = (input.dtSec > 0.0 && std::isfinite(input.dtSec)) ? (input.dtSec / SecPerYear) : NominalOaeEpochYr;

    for (size_t b = 0; b < size_t(ws.basinCount); ++b) {
        const auto& bWet = ws.basinWet[b];
        if (bWet.empty()) continue;
        double bArea = 0.0;
        for (int32_t c : bWet) bArea += grid.area[size_t(c)];
        const double sBasin = bArea > 0.0 ? (ws.basinOverturnPsiM3S[b] / (RefOverturnVelocityMs * bArea)) : 0.0;
        const double tDeep = std::clamp(ws.basinDeepTemp[b], 250.0, 360.0);
        // Weiss (1970) dissolved O2 solubility vs (T, S) & Demaison & Moore (1980) / Jenkyns (2010) deep redox.
        const double o2SolDeep = o2Ratio * core::approx::exp(
            1750.0 * (1.0 / tDeep - 1.0 / DeepTemp) - 0.0063 * (ws.basinTargetSal[b] - TeosRefSalinityKgM3));
        const double respDemand = core::approx::exp(0.0693147 * std::clamp(tDeep - DeepTemp, -10.0, 45.0));

        for (int32_t c : bWet) {
            const size_t ci = size_t(c);
            const auto& cell = ws.cells[ci];
            double frontRate = 0.0, perim = 0.0;
            for (uint8_t f = 0; f < cell.openCount; ++f) {
                const uint8_t k = cell.openFaces[f];
                const size_t j = size_t(cell.across[k]);
                const auto& e = grid.edges[size_t(grid.cellEdges[ci][k])];
                const geometry::Vec3 nOut = e.normal * (e.left == c ? 1.0 : -1.0);
                const double convSpd = std::max(0.0, dot(ocean.oceanCurrent[ci] - ocean.oceanCurrent[j], nOut));
                const double oppSpd = dot(ocean.oceanCurrent[ci], ocean.oceanCurrent[j]) < 0.0
                    ? std::min(length(ocean.oceanCurrent[ci]), length(ocean.oceanCurrent[j])) : 0.0;
                const double gradT = std::abs(ws.sst[ci] - ws.sst[j]) / std::max(e.distance, 1.0);
                frontRate += e.length * std::max(convSpd, oppSpd) * gradT;
                perim += e.length;
            }
            const double rFog = perim > 0.0 ? (frontRate / perim) : 0.0;
            const double fog = rFog > 1.5e-7 ? ((1.0 - ws.ice[ci]) * (-core::approx::expm1(-(rFog - 1.5e-7) / 1.5e-6))) : 0.0;
            ocean.convergenceFog[ci] = float(std::clamp(fog, 0.0, 1.0));

            const double o2SolSurf = o2Ratio * core::approx::exp(
                1750.0 * (1.0 / std::clamp(ws.sst[ci], 250.0, 360.0) - 1.0 / DeepTemp) - 0.0063 * (ws.sal[ci] - TeosRefSalinityKgM3));
            const double prod = (0.6 + 0.4 * (1.0 - 0.8 * ws.ice[ci]))
                * (1.0 + std::clamp(double(ocean.oceanUpwelling[ci]) / 5.0e-6, 0.0, 1.5));
            const double shallowMix = std::clamp(1.0 - (cell.depth - MixedDepth) / 240.0, 0.0, 1.0);
            const double localSink = std::clamp((ws.mocDownwellM3S[ci] / grid.area[ci]) / (4.0 * RefOverturnVelocityMs), 0.0, 0.5);
            const double ventRatio = (sBasin * o2SolDeep + (shallowMix + localSink) * o2SolSurf) / std::max(0.25, respDemand * prod);
            const double vent = ventRatio / (ventRatio + 0.35);
            const double deepFrac = std::clamp((cell.depth - MixedDepth) / 140.0, 0.0, 1.0);
            const double anoxia = deepFrac * std::clamp((0.35 - vent) / 0.35, 0.0, 1.0);
            ocean.deepVentilation[ci] = float(std::clamp(vent, 0.0, 1.0));
            ocean.anoxiaIndex[ci] = float(anoxia);
            const double dShale = (ws.sst[ci] < 350.0 && anoxia > 0.0) ? (BlackShaleMaxRateMYr * anoxia * prod * dtYr) : 0.0;
            if (input.dtSec > 0.0) ocean.blackShaleDepositedM[ci] += float(dShale);
            else ocean.blackShaleDepositedM[ci] = float(dShale);
        }
    }
}

} // namespace derivean::ocean
