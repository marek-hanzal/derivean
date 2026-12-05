#include "glaciology/fn/StepGlaciology.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/GiaRelaxation.hpp"
#include "glaciology/fn/GlacialBasalHeat.hpp"
#include "glaciology/fn/IceMassBalance.hpp"
#include "glaciology/fn/ShallowIceFlow.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::glaciology {
namespace {

struct GlaciologyScratch {
    std::vector<uint8_t> submergedMask;
    std::vector<double> bedTempK, iceSurfTempK, bedPrecipMYr, geothermalWm2, hIceM, dhMbM, basalWarmFactor, basalMeltM, ablationMeltM3;
    std::vector<float> fluxIntegralM2, occupancyYears;
    std::vector<geometry::Vec3> flowFluxVecM2;
    ShallowIceScratch sia;
};

void ensureIceStateSize(IceState& ice, size_t n) {
    if (ice.thicknessM.size() != n) ice.thicknessM.assign(n, 0.0f);
    if (ice.giaEffectiveLoadM.size() != n) ice.giaEffectiveLoadM.assign(n, 0.0f);
    if (ice.occupancyYears.size() != n) ice.occupancyYears.assign(n, 0.0f);
    if (ice.fluxIntegralM2.size() != n) ice.fluxIntegralM2.assign(n, 0.0f);
    if (ice.flowFluxVecM2.size() != n) ice.flowFluxVecM2.assign(n, geometry::Vec3{});
    if (ice.ablationMeltM3Yr.size() != n) ice.ablationMeltM3Yr.assign(n, 0.0);
}
void applyMarineWaterTransfer(ocean::OceanState& ocean, double deltaIceWaterM3, bool localSurface) {
    if (deltaIceWaterM3 == 0.0) return;
    if (localSurface && !ocean.marineCellM3.empty()) {
        double marineSum = 0.0, maxVal = -1.0;
        size_t maxIdx = 0;
        for (size_t i = 0; i < ocean.marineCellM3.size(); ++i) {
            marineSum += ocean.marineCellM3[i];
            if (ocean.marineCellM3[i] > maxVal) { maxVal = ocean.marineCellM3[i]; maxIdx = i; }
        }
        if (marineSum > 0.0) {
            const double scale = std::max(0.0, 1.0 - deltaIceWaterM3 / marineSum);
            double newSum = 0.0;
            for (double& cell : ocean.marineCellM3) { cell *= scale; newSum += cell; }
            ocean.marineCellM3[maxIdx] = std::max(0.0, ocean.marineCellM3[maxIdx] + ((marineSum - deltaIceWaterM3) - newSum));
        } else if (deltaIceWaterM3 < 0.0) {
            const double share = (-deltaIceWaterM3) / double(ocean.marineCellM3.size());
            for (double& cell : ocean.marineCellM3) cell += share;
        }
    }
    ocean.surfaceWater = std::max(0.0, ocean.surfaceWater - deltaIceWaterM3);
}
// Grounded continental ice sheets occupy subaerial land only; open ocean, isolated marine basins,
// and deep inland lakes form floating sea/lake ice separately (ocean::seaIce, water::FreshwaterIce).
bool isCellSubmerged(const GlaciologyContext& ctx, size_t i, bool hasOcean) {
    const double elev = double(ctx.elevation[i]);
    return (hasOcean && ctx.ocean.oceanWet[i] != 0) || (ocean::marineLevelAt(ctx.ocean, ctx.elevation, i) > elev)
        || (i < ctx.ocean.marineCellM3.size() && ctx.ocean.marineCellM3[i] > 0.0)
        || (i < ctx.freshwaterLevel.size() && double(ctx.freshwaterLevel[i]) > elev)
        || (i < ctx.freshwaterCellM3.size() && ctx.freshwaterCellM3[i] > 0.0);
}
template<class Fn> void forGlacierCells(size_t n, core::Workers* workers, Fn&& fn) {
    if (workers && n >= 2048) workers->parallelFor(int(n), fn, 512);
    else fn(0, int(n));
}
} // namespace

void clearIceState(IceState& ice, size_t cellCount) {
    ice.thicknessM.assign(cellCount, 0.0f); ice.giaEffectiveLoadM.assign(cellCount, 0.0f);
    ice.occupancyYears.assign(cellCount, 0.0f); ice.fluxIntegralM2.assign(cellCount, 0.0f);
    ice.flowFluxVecM2.assign(cellCount, geometry::Vec3{}); ice.ablationMeltM3Yr.assign(cellCount, 0.0);
    ice.lastSolveConverged = true;
}

double stepGlaciology(GlaciologyContext& ctx, double dtYears, core::Workers* workers) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t n = size_t(grid.cells);
    ctx.ice.lastSolveConverged = true;
    if (n == 0 || ctx.elevation.size() != n || !(dtYears > 0.0)) return 0.0;
    ensureIceStateSize(ctx.ice, n);
    const auto finishZero = [&] {
        std::fill(ctx.ice.ablationMeltM3Yr.begin(), ctx.ice.ablationMeltM3Yr.end(), 0.0);
        relaxGiaLoad(ctx.ice, dtYears, ctx.mantlePotentialKelvin, workers);
        return 0.0;
    };
    if (!((ctx.ocean.surfaceWater + ctx.iceSheetWaterM3) > 0.0)) return finishZero();

    const bool hasOcean = ctx.ocean.surfaceWater > 0.0 && ctx.ocean.seaLevel != ocean::DryWaterLevel && ctx.ocean.oceanWet.size() == n;
    const double refElev = hasOcean ? ctx.ocean.seaLevel : 0.0;
    const MassBalanceForcing forcing = buildMassBalanceForcing(
        ctx.co2Bar, ctx.oxygenBar, ctx.surfacePressurePa, ctx.surfaceKelvin, ctx.tropopauseKelvin,
        refElev, ctx.surfaceThermalResponse, hasOcean, ctx.obliquityRad, ctx.eccentricity, ctx.precessionPhaseRad);
    // Authoritative spatial precipitation (including valid all-zero arid states) is respected;
    // the analytic fallback applies only when no spatial precipitation field was supplied.
    const bool useSpatialPrecip = (ctx.precipitation.size() == n);
    bool useSpatialTemp = (ctx.temperature.size() == n);
    if (useSpatialTemp) {
        double tempArea = 0.0, areaSum = 0.0;
        for (size_t i = 0; i < n; ++i) { tempArea += double(ctx.temperature[i]) * grid.area[i]; areaSum += grid.area[i]; }
        const double meanT = areaSum > 0.0 ? (tempArea / areaSum) : 0.0;
        if (!std::isfinite(meanT) || std::abs(meanT - ctx.surfaceKelvin) > 12.0) useSpatialTemp = false;
    }

    static thread_local GlaciologyScratch tlsWs;
    auto& ws = tlsWs;
    ws.submergedMask.resize(n); ws.bedTempK.resize(n); ws.iceSurfTempK.resize(n); ws.bedPrecipMYr.resize(n);
    ws.geothermalWm2.resize(n); ws.hIceM.resize(n); ws.dhMbM.resize(n); ws.basalWarmFactor.resize(n); ws.basalMeltM.resize(n);
    const bool hasMantleT = ctx.mantleTemp.size() == n, hasGeotherm = ctx.geotherm.size() == n;
    forGlacierCells(n, workers, [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const bool wet = isCellSubmerged(ctx, i, hasOcean);
            ws.submergedMask[i] = wet ? 1u : 0u;
            const double bedT = useSpatialTemp ? double(ctx.temperature[i])
                : bedSurfaceTemperatureK(grid.centre[i].z, double(ctx.elevation[i]), hasMantleT ? double(ctx.mantleTemp[i]) : 0.0, forcing);
            ws.bedTempK[i] = bedT;
            ws.bedPrecipMYr[i] = wet ? 0.0
                : (useSpatialPrecip ? std::max(0.0, double(ctx.precipitation[i])) : (hasOcean ? fallbackPrecipitationMYr(bedT) : 0.0));
            ws.geothermalWm2[i] = (hasGeotherm && ctx.geotherm[i] > 0.0f) ? petrology::FelsicConductivity * double(ctx.geotherm[i]) : 0.065;
            ws.hIceM[i] = wet ? 0.0 : std::max(0.0, double(ctx.ice.thicknessM[i]));
        }
    });
    double maxInitialIce = 0.0, minDryTempK = 1.0e9, peakAccumRateMYr = 0.0;
    for (size_t i = 0; i < n; ++i) {
        maxInitialIce = std::max(maxInitialIce, ws.hIceM[i]);
        if (ws.submergedMask[i] == 0u) {
            minDryTempK = std::min(minDryTempK, ws.bedTempK[i]);
            peakAccumRateMYr = std::max(peakAccumRateMYr, ws.bedPrecipMYr[i]);
        }
    }
    if (maxInitialIce == 0.0 && ctx.iceSheetWaterM3 == 0.0 && minDryTempK > IceMeltingPointK + 9.0) return finishZero();
    constexpr double TargetSubstepMaxDhM = 250.0, RhoG = IceDensityKgM3 * physics::Gravity;
    constexpr int MaxSubsteps = 32;
    const int substeps = std::clamp(int(std::ceil(std::max(peakAccumRateMYr, 0.05) * dtYears / TargetSubstepMaxDhM)), 1, MaxSubsteps);
    const double dtSub = dtYears / double(substeps);
    const double maxTotalIceWaterM3 = std::max(0.0, ctx.ocean.surfaceWater - ctx.freshwaterVolumeM3) + ctx.iceSheetWaterM3;
    // Stage mutable IceState history & local ablation meltwater in scratch; commit atomically on convergence.
    ws.fluxIntegralM2.assign(ctx.ice.fluxIntegralM2.begin(), ctx.ice.fluxIntegralM2.end());
    ws.occupancyYears.assign(ctx.ice.occupancyYears.begin(), ctx.ice.occupancyYears.end());
    ws.flowFluxVecM2.assign(ctx.ice.flowFluxVecM2.begin(), ctx.ice.flowFluxVecM2.end());
    ws.ablationMeltM3.assign(n, 0.0);

    for (int step = 0; step < substeps; ++step) {
        forGlacierCells(n, workers, [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                if (ws.submergedMask[i] != 0u) { ws.iceSurfTempK[i] = ws.bedTempK[i]; ws.dhMbM[i] = 0.0; continue; }
                const auto mb = evaluateSurfaceMassBalance(ws.bedTempK[i], ws.hIceM[i], grid.centre[i].z, ws.bedPrecipMYr[i], forcing);
                ws.iceSurfTempK[i] = mb.iceSurfaceKelvin;
                ws.dhMbM[i] = mb.netBalanceIceMYr * dtSub;
            }
        });

        double currentIceWaterM3 = 0.0, requestedAccumWaterM3 = 0.0, meltReturnWaterM3 = 0.0;
        for (size_t i = 0; i < n; ++i) {
            currentIceWaterM3 += ws.hIceM[i] * grid.area[i] * IceToWaterRatio;
            if (ws.dhMbM[i] > 0.0) requestedAccumWaterM3 += ws.dhMbM[i] * grid.area[i] * IceToWaterRatio;
            else if (ws.dhMbM[i] < 0.0) meltReturnWaterM3 += std::min(ws.hIceM[i], -ws.dhMbM[i]) * grid.area[i] * IceToWaterRatio;
        }
        const double availForAccumM3 = std::max(0.0, maxTotalIceWaterM3 - currentIceWaterM3 + meltReturnWaterM3);
        const double accumScale = requestedAccumWaterM3 > availForAccumM3 && requestedAccumWaterM3 > 0.0
            ? (availForAccumM3 / requestedAccumWaterM3) : 1.0;

        // Pass A: commit surface mass balance into an immutable post-MB thickness field.
        forGlacierCells(n, workers, [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                if (ws.submergedMask[i] != 0u) { ws.hIceM[i] = 0.0; continue; }
                const double hPrev = ws.hIceM[i];
                const double dh = ws.dhMbM[i] > 0.0 ? (ws.dhMbM[i] * accumScale) : ws.dhMbM[i];
                ws.hIceM[i] = std::max(0.0, hPrev + dh);
                if (dh < 0.0) ws.ablationMeltM3[i] += (hPrev - ws.hIceM[i]) * grid.area[i] * IceToWaterRatio;
            }
        });
        // Pass B: read-only basal thermal & melt evaluation over the immutable post-MB field.
        forGlacierCells(n, workers, [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                ws.basalWarmFactor[i] = 0.0; ws.basalMeltM[i] = 0.0;
                if (ws.submergedMask[i] != 0u || !(ws.hIceM[i] > 0.0)) continue;
                const double hAfterMb = ws.hIceM[i], sI = double(ctx.elevation[i]) + hAfterMb;
                double maxSlope = 0.0;
                for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                    const size_t nb = size_t(grid.neighbors[i][k]);
                    const double sNb = ws.submergedMask[nb] != 0u
                        ? std::max(double(ctx.elevation[nb]), refElev) : (double(ctx.elevation[nb]) + ws.hIceM[nb]);
                    maxSlope = std::max(maxSlope, std::max(0.0, sI - sNb) / std::max(1.0, grid.edges[size_t(grid.cellEdges[i][k])].distance));
                }
                const double dh = ws.dhMbM[i] > 0.0 ? (ws.dhMbM[i] * accumScale) : ws.dhMbM[i];
                const double tauBPa = std::min(IceBasalYieldStressPa, RhoG * hAfterMb * maxSlope);
                const BasalThermalState basal = evaluateBasalThermalWithCreep(
                    hAfterMb, ws.iceSurfTempK[i], ws.geothermalWm2[i], tauBPa, dh > 0.0 ? (dh / dtSub) : 0.0);
                ws.basalWarmFactor[i] = basal.warmBedFactor;
                ws.basalMeltM[i] = std::min(hAfterMb, basal.basalMeltMPerYr * dtSub);
            }
        });
        // Pass C: apply basal melt separately so Pass B never observes concurrent writes.
        forGlacierCells(n, workers, [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                if (!(ws.basalMeltM[i] > 0.0)) continue;
                const double hPrev = ws.hIceM[i];
                ws.hIceM[i] = std::max(0.0, hPrev - ws.basalMeltM[i]);
                ws.ablationMeltM3[i] += (hPrev - ws.hIceM[i]) * grid.area[i] * IceToWaterRatio;
            }
        });
        const ShallowIceStepResult sia = stepShallowIceFlow(
            grid, ctx.elevation, ws.submergedMask, refElev, ws.iceSurfTempK, ws.geothermalWm2,
            ws.hIceM, ws.fluxIntegralM2, dtSub, ws.sia, workers, ws.basalWarmFactor,
            ws.flowFluxVecM2, ctx.maxSiaCgIters);
        if (!sia.converged) { ctx.ice.lastSolveConverged = false; return 0.0; }
        forGlacierCells(n, workers, [&](int begin, int end) {
            for (int c = begin; c < end; ++c)
                if (ws.hIceM[size_t(c)] > GroundedIceOccupancyThresholdM) ws.occupancyYears[size_t(c)] += float(dtSub);
        });
    }
    double newIceWaterM3 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (ws.hIceM[i] > 0.0 && ws.hIceM[i] <= 1.0e-6 && ws.submergedMask[i] == 0u)
            ws.ablationMeltM3[i] += ws.hIceM[i] * grid.area[i] * IceToWaterRatio;
        ctx.ice.thicknessM[i] = ws.hIceM[i] > 1.0e-6 ? float(ws.hIceM[i]) : 0.0f;
        ctx.ice.fluxIntegralM2[i] = ws.fluxIntegralM2[i]; ctx.ice.occupancyYears[i] = ws.occupancyYears[i];
        ctx.ice.flowFluxVecM2[i] = ws.flowFluxVecM2[i]; ctx.ice.ablationMeltM3Yr[i] = ws.ablationMeltM3[i] / dtYears;
        newIceWaterM3 += double(ctx.ice.thicknessM[i]) * grid.area[i] * IceToWaterRatio;
    }
    if (newIceWaterM3 > maxTotalIceWaterM3 && newIceWaterM3 > 0.0) {
        const double shrink = (maxTotalIceWaterM3 / newIceWaterM3) * (1.0 - 1.0e-7);
        newIceWaterM3 = 0.0;
        for (size_t i = 0; i < n; ++i) {
            ctx.ice.thicknessM[i] = float(double(ctx.ice.thicknessM[i]) * shrink);
            newIceWaterM3 += double(ctx.ice.thicknessM[i]) * grid.area[i] * IceToWaterRatio;
        }
    }
    const double deltaIceWaterM3 = newIceWaterM3 - ctx.iceSheetWaterM3;
    applyMarineWaterTransfer(ctx.ocean, deltaIceWaterM3, ctx.localSurface);
    ctx.iceSheetWaterM3 = newIceWaterM3;
    relaxGiaLoad(ctx.ice, dtYears, ctx.mantlePotentialKelvin, workers);
    return deltaIceWaterM3;
}

} // namespace derivean::glaciology
