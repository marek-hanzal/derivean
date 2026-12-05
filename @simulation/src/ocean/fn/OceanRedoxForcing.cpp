#include "ocean/fn/OceanInternal.hpp"

#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::ocean {
namespace {

constexpr double SecPerYear = 365.25 * 86400.0;
constexpr double RefHemisphereAreaM2 = 4.2e13; // m², North Atlantic basin reference area (Rahmstorf 2002)

} // namespace

void computeFreshwaterRunoffMs(const grid::IcoGrid& grid, std::span<const double> riverRunoffM3Yr,
                               std::span<const double> ablationMeltM3Yr, OceanWorkspace& ws) {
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
    addSpan(riverRunoffM3Yr);
    addSpan(ablationMeltM3Yr);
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

BasinOverturnSummary evaluateBasinOverturning(const grid::IcoGrid& grid, const OceanWorkspace& ws,
                                              size_t basin, double omega) {
    BasinOverturnSummary out{};
    const auto& bWet = ws.basinWet[basin];
    if (bWet.size() < 2) return out;
    double rhoSum = 0.0;
    for (int32_t c : bWet) {
        const size_t ci = size_t(c);
        out.bArea += grid.area[ci];
        rhoSum += grid.area[ci] * seawaterDensityKgM3(ws.sst[ci], ws.sal[ci]);
    }
    out.rhoBar = out.bArea > 0.0 ? (rhoSum / out.bArea) : TeosRefDensityKgM3;
    const double rhoAbyss = seawaterDensityKgM3(ws.basinDeepTemp[basin], ws.basinTargetSal[basin]);
    out.rhoSinkRef = std::max(out.rhoBar, rhoAbyss);

    std::array<double, 2> hemArea{}, polarArea{};
    for (int32_t c : bWet) {
        const size_t ci = size_t(c);
        const size_t h = ws.sinLatV[ci] < 0.0 ? 1u : 0u;
        const double mLat = std::clamp((std::abs(ws.sinLatV[ci]) - 0.74) / 0.12, 0.0, 1.0);
        const double dRho = std::max(0.0, seawaterDensityKgM3(ws.sst[ci], ws.sal[ci]) - out.rhoSinkRef);
        hemArea[h] += grid.area[ci];
        polarArea[h] += grid.area[ci] * mLat;
        out.polarExcess[h] += grid.area[ci] * mLat * dRho;
    }
    const double fRef = std::max(2.0e-5, 2.0 * omega * 0.82);
    for (size_t h = 0; h < 2; ++h) {
        if (!(polarArea[h] > 0.0) || !(out.polarExcess[h] > 0.0)) continue;
        const double meanDRho = out.polarExcess[h] / polarArea[h];
        const double gPrime = physics::Gravity * (meanDRho / TeosRefDensityKgM3);
        const double psiGeo = 0.85 * (gPrime * ThermoclineDepth * ThermoclineDepth) / fRef;
        const double areaScale = std::min(1.8, hemArea[h] / RefHemisphereAreaM2);
        out.psiHem[h] = std::min(psiGeo * areaScale, 7.5e-7 * hemArea[h]);
    }
    out.psiTotal = out.psiHem[0] + out.psiHem[1];
    return out;
}

double redoxOxygenRatio(radiation::DryGasColumn dryGases) {
    return (dryGases.oxygenWeightPa > 0.0 || dryGases.carbonWeightPa > 0.0)
        ? std::clamp(dryGases.oxygenWeightPa / 21'000.0, 0.0, 2.0) : 1.0;
}

// Weiss (1970) dissolved O2 solubility vs (T, S) & Demaison & Moore (1980) / Jenkyns (2010) deep redox.
CellRedoxState evaluateCellRedox(double depthM, double sstK, double salKgM3, double iceFrac,
                                 double upwellingMs, double localDownwellMs,
                                 double sBasin, double o2Ratio, double o2SolDeep, double respDemand) {
    const double o2SolSurf = o2Ratio * core::approx::exp(
        1750.0 * (1.0 / std::clamp(sstK, 250.0, 360.0) - 1.0 / DeepTemp) - 0.0063 * (salKgM3 - TeosRefSalinityKgM3));
    const double prod = (0.6 + 0.4 * (1.0 - 0.8 * iceFrac))
        * (1.0 + std::clamp(upwellingMs / 5.0e-6, 0.0, 1.5));
    const double shallowMix = std::clamp(1.0 - (depthM - MixedDepth) / 240.0, 0.0, 1.0);
    const double localSink = std::clamp(localDownwellMs / (4.0 * RefOverturnVelocityMs), 0.0, 0.5);
    const double ventRatio = (sBasin * o2SolDeep + (shallowMix + localSink) * o2SolSurf) / std::max(0.25, respDemand * prod);
    const double vent = ventRatio / (ventRatio + 0.35);
    const double deepFrac = std::clamp((depthM - MixedDepth) / 140.0, 0.0, 1.0);
    const double anoxia = deepFrac * std::clamp((0.35 - vent) / 0.35, 0.0, 1.0);
    return {std::clamp(vent, 0.0, 1.0), anoxia, prod};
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
    const double o2Ratio = redoxOxygenRatio(input.dryGases);

    for (size_t b = 0; b < size_t(ws.basinCount); ++b) {
        const auto& bWet = ws.basinWet[b];
        if (bWet.empty()) continue;
        double bArea = 0.0;
        for (int32_t c : bWet) bArea += grid.area[size_t(c)];
        const double sBasin = bArea > 0.0 ? (ws.basinOverturnPsiM3S[b] / (RefOverturnVelocityMs * bArea)) : 0.0;
        const double tDeep = std::clamp(ws.basinDeepTemp[b], 250.0, 360.0);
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

            // Instantaneous deep redox diagnostics only; persistent blackShaleDepositedM is owned by depositBlackShale.
            const CellRedoxState rx = evaluateCellRedox(
                cell.depth, ws.sst[ci], ws.sal[ci], ws.ice[ci], double(ocean.oceanUpwelling[ci]),
                ws.mocDownwellM3S[ci] / grid.area[ci], sBasin, o2Ratio, o2SolDeep, respDemand);
            ocean.deepVentilation[ci] = float(rx.ventilation);
            ocean.anoxiaIndex[ci] = float(rx.anoxia);
        }
    }
}

} // namespace derivean::ocean
