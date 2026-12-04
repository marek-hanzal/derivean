#include "glaciology/fn/StepGlaciology.hpp"

#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/GiaRelaxation.hpp"
#include "glaciology/fn/IceMassBalance.hpp"
#include "glaciology/fn/ShallowIceFlow.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::glaciology {
namespace {

struct GlaciologyScratch {
    std::vector<double> bedTempK, iceSurfTempK, bedPrecipMYr, geothermalWm2, hIceM, dhMbM;
    ShallowIceScratch sia;
};

void ensureIceStateSize(IceState& ice, size_t n) {
    if (ice.thicknessM.size() != n) ice.thicknessM.assign(n, 0.0f);
    if (ice.giaEffectiveLoadM.size() != n) ice.giaEffectiveLoadM.assign(n, 0.0f);
    if (ice.occupancyYears.size() != n) ice.occupancyYears.assign(n, 0.0f);
    if (ice.fluxIntegralM2.size() != n) ice.fluxIntegralM2.assign(n, 0.0f);
}

// Reconciles marine cell volumes conservatively for a signed ocean->ice water transfer `deltaIceWaterM3`.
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
            const double residual = (marineSum - deltaIceWaterM3) - newSum;
            ocean.marineCellM3[maxIdx] = std::max(0.0, ocean.marineCellM3[maxIdx] + residual);
        } else if (deltaIceWaterM3 < 0.0) {
            const double share = (-deltaIceWaterM3) / double(ocean.marineCellM3.size());
            for (double& cell : ocean.marineCellM3) cell += share;
        }
    }
    ocean.surfaceWater = std::max(0.0, ocean.surfaceWater - deltaIceWaterM3);
}

} // namespace

void clearIceState(IceState& ice, size_t cellCount) {
    ice.thicknessM.assign(cellCount, 0.0f);
    ice.giaEffectiveLoadM.assign(cellCount, 0.0f);
    ice.occupancyYears.assign(cellCount, 0.0f);
    ice.fluxIntegralM2.assign(cellCount, 0.0f);
}

double stepGlaciology(GlaciologyContext& ctx, double dtYears, core::Workers* workers) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t n = size_t(grid.cells);
    if (n == 0 || ctx.elevation.size() != n || !(dtYears > 0.0)) return 0.0;
    ensureIceStateSize(ctx.ice, n);

    if (!((ctx.ocean.surfaceWater + ctx.iceSheetWaterM3) > 0.0)) {
        relaxGiaLoad(ctx.ice, dtYears, ctx.mantlePotentialKelvin, workers);
        return 0.0;
    }

    const bool hasOcean = ctx.ocean.surfaceWater > 0.0
        && ctx.ocean.seaLevel != ocean::DryWaterLevel
        && ctx.ocean.oceanWet.size() == n;
    const double refElev = hasOcean ? ctx.ocean.seaLevel : 0.0;
    const MassBalanceForcing forcing = buildMassBalanceForcing(
        ctx.co2Bar, ctx.oxygenBar, ctx.surfacePressurePa, ctx.surfaceKelvin,
        ctx.tropopauseKelvin, refElev, ctx.surfaceThermalResponse, hasOcean);

    bool useSpatialPrecip = (ctx.precipitation.size() == n);
    if (useSpatialPrecip) {
        double precipSum = 0.0;
        for (size_t i = 0; i < n; ++i) precipSum += double(ctx.precipitation[i]);
        if (!(precipSum > 0.0)) useSpatialPrecip = false;
    }
    bool useSpatialTemp = (ctx.temperature.size() == n);
    if (useSpatialTemp) {
        double tempArea = 0.0, areaSum = 0.0;
        for (size_t i = 0; i < n; ++i) { tempArea += double(ctx.temperature[i]) * grid.area[i]; areaSum += grid.area[i]; }
        const double meanT = areaSum > 0.0 ? (tempArea / areaSum) : 0.0;
        if (!std::isfinite(meanT) || std::abs(meanT - ctx.surfaceKelvin) > 12.0) useSpatialTemp = false;
    }

    static thread_local GlaciologyScratch tlsWs;
    GlaciologyScratch& ws = tlsWs;
    ws.bedTempK.resize(n); ws.iceSurfTempK.resize(n); ws.bedPrecipMYr.resize(n);
    ws.geothermalWm2.resize(n); ws.hIceM.resize(n); ws.dhMbM.resize(n);

    const bool hasMantleT = ctx.mantleTemp.size() == n;
    const bool hasGeotherm = ctx.geotherm.size() == n;
    const auto prepCells = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const bool wet = hasOcean && ctx.ocean.oceanWet[i] != 0;
            const double bedT = useSpatialTemp
                ? double(ctx.temperature[i])
                : bedSurfaceTemperatureK(grid.centre[i].z, double(ctx.elevation[i]),
                                         hasMantleT ? double(ctx.mantleTemp[i]) : 0.0, forcing);
            ws.bedTempK[i] = bedT;
            ws.bedPrecipMYr[i] = wet ? 0.0
                : (useSpatialPrecip ? std::max(0.0, double(ctx.precipitation[i]))
                                    : (hasOcean ? fallbackPrecipitationMYr(bedT) : 0.0));
            ws.geothermalWm2[i] = (hasGeotherm && ctx.geotherm[i] > 0.0f)
                ? petrology::FelsicConductivity * double(ctx.geotherm[i]) : 0.065;
            ws.hIceM[i] = wet ? 0.0 : std::max(0.0, double(ctx.ice.thicknessM[i]));
        }
    };
    if (workers && n >= 2048) workers->parallelFor(int(n), prepCells, 512);
    else prepCells(0, int(n));

    double maxInitialIce = 0.0, minDryTempK = 1.0e9, peakAccumRateMYr = 0.0;
    for (size_t i = 0; i < n; ++i) {
        maxInitialIce = std::max(maxInitialIce, ws.hIceM[i]);
        if (!hasOcean || ctx.ocean.oceanWet[i] == 0) {
            minDryTempK = std::min(minDryTempK, ws.bedTempK[i]);
            peakAccumRateMYr = std::max(peakAccumRateMYr, ws.bedPrecipMYr[i]);
        }
    }
    if (maxInitialIce == 0.0 && ctx.iceSheetWaterM3 == 0.0 && minDryTempK > IceMeltingPointK + 9.0) {
        relaxGiaLoad(ctx.ice, dtYears, ctx.mantlePotentialKelvin, workers);
        return 0.0;
    }

    constexpr double TargetSubstepMaxDhM = 250.0;
    constexpr int MaxSubsteps = 32;
    const int substeps = std::clamp(int(std::ceil(std::max(peakAccumRateMYr, 0.05) * dtYears / TargetSubstepMaxDhM)), 1, MaxSubsteps);
    const double dtSub = dtYears / double(substeps);
    const double maxTotalIceWaterM3 = std::max(0.0, ctx.ocean.surfaceWater - ctx.freshwaterVolumeM3) + ctx.iceSheetWaterM3;

    for (int step = 0; step < substeps; ++step) {
        const auto evalMb = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                if (hasOcean && ctx.ocean.oceanWet[i] != 0) {
                    ws.iceSurfTempK[i] = ws.bedTempK[i];
                    ws.dhMbM[i] = 0.0;
                    continue;
                }
                const auto mb = evaluateSurfaceMassBalance(
                    ws.bedTempK[i], ws.hIceM[i], std::abs(grid.centre[i].z), ws.bedPrecipMYr[i], forcing);
                ws.iceSurfTempK[i] = mb.iceSurfaceKelvin;
                ws.dhMbM[i] = mb.netBalanceIceMYr * dtSub;
            }
        };
        if (workers && n >= 2048) workers->parallelFor(int(n), evalMb, 512);
        else evalMb(0, int(n));

        double currentIceWaterM3 = 0.0, requestedAccumWaterM3 = 0.0, meltReturnWaterM3 = 0.0;
        for (size_t i = 0; i < n; ++i) {
            currentIceWaterM3 += ws.hIceM[i] * grid.area[i] * IceToWaterRatio;
            if (ws.dhMbM[i] > 0.0) requestedAccumWaterM3 += ws.dhMbM[i] * grid.area[i] * IceToWaterRatio;
            else if (ws.dhMbM[i] < 0.0) meltReturnWaterM3 += std::min(ws.hIceM[i], -ws.dhMbM[i]) * grid.area[i] * IceToWaterRatio;
        }
        const double availForAccumM3 = std::max(0.0, maxTotalIceWaterM3 - currentIceWaterM3 + meltReturnWaterM3);
        const double accumScale = requestedAccumWaterM3 > availForAccumM3 && requestedAccumWaterM3 > 0.0
            ? (availForAccumM3 / requestedAccumWaterM3) : 1.0;

        const auto applyMb = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                if (hasOcean && ctx.ocean.oceanWet[i] != 0) continue;
                const double dh = ws.dhMbM[i] > 0.0 ? (ws.dhMbM[i] * accumScale) : ws.dhMbM[i];
                ws.hIceM[i] = std::max(0.0, ws.hIceM[i] + dh);
            }
        };
        if (workers && n >= 2048) workers->parallelFor(int(n), applyMb, 512);
        else applyMb(0, int(n));

        stepShallowIceFlow(grid, ctx.elevation,
                           hasOcean ? std::span<const uint8_t>(ctx.ocean.oceanWet) : std::span<const uint8_t>{},
                           refElev, ws.iceSurfTempK, ws.geothermalWm2, ws.hIceM,
                           ctx.ice.fluxIntegralM2, dtSub, ws.sia, workers);

        const auto accumOcc = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                if (ws.hIceM[size_t(c)] > GroundedIceOccupancyThresholdM)
                    ctx.ice.occupancyYears[size_t(c)] += float(dtSub);
            }
        };
        if (workers && n >= 2048) workers->parallelFor(int(n), accumOcc, 512);
        else accumOcc(0, int(n));
    }

    double newIceWaterM3 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        ctx.ice.thicknessM[i] = ws.hIceM[i] > 1.0e-6 ? float(ws.hIceM[i]) : 0.0f;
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
