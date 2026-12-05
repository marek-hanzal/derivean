#include "weather/fn/SpectralAirInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "weather/constant/Weather.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::weather {
namespace {

struct MoistureRowTotals {
    double oceanM2{}, lakeKg{}, vap{}, snow{}, surf{}, soil{};
};

} // namespace

void stepSpectralAirMoisture(SpectralAir& air, const SpectralAirContext& ctx, AirStepWorkspace& aws,
                             double dt, core::Workers* workers) {
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);
    ensureBasisCaches(b, aws);
    prepareStormPrecip(air, aws.preparedStorms);
    const bool hasActiveStorms = !aws.preparedStorms.empty();

    constexpr double SoilCapKgM2 = 180.0;
    const double sphereArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const double areaScale = (2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius) / double(nLon);
    const double condenseFrac = -core::approx::expm1(-dt / 9000.0);
    const double runoffFrac = -core::approx::expm1(-dt / (3.0 * 86400.0));
    const double baseflowFrac = -core::approx::expm1(-dt / (14.0 * 86400.0));
    const double cloudGrowFrac = -core::approx::expm1(-dt / (9.0 * 3600.0));
    const double cloudDecayFrac = -core::approx::expm1(-dt / (13.0 * 3600.0));
    const double dustDryDecay = core::approx::exp(-dt / (4.0 * 86400.0));
    const bool hasOceanWater = ctx.ocean.surfaceWater > 0.0;
    const bool hasOceanReturn = ctx.ocean.surfaceWater > ctx.hydrology.freshwaterVolume && air.waterLedger.oceanMassKg > 0.0;
    const double inv1000Dt = dt > 0.0 ? 1.0 / (1000.0 * dt) : 0.0;
    const double dtOver3600 = dt / 3600.0, meltScale = (3.5 / 86400.0) * dt;
    const double dustWashScale = -dt * 600.0, dustSrcScale = 1.5e-12 * dt;
    // Column heat capacity for ECMWF IFS CY46R1 Part IV Eq. 12.24 latent heating (docs/credits/atmosphere.md).
    const auto refThermo = radiation::airPointThermodynamics(
        air.gas, std::max(1.0, air.referencePressurePa),
        std::max(180.0, ctx.climate.surfaceKelvin), std::max(0.0, air.waterLedger.vapourMassKg / sphereArea));
    const double invCpOverG = physics::Gravity / std::clamp(refThermo.heatCapacityJkgK, 600.0, 3000.0);
    const double refPressFloor = std::max(100.0, air.referencePressurePa);

    const bool useBasisLon = b.cosLon.size() == size_t(nLon) && b.sinLon.size() == size_t(nLon);
    const double* __restrict cosLonPtr = useBasisLon ? b.cosLon.data() : aws.fallbackCosLon.data();
    const double* __restrict sinLonPtr = useBasisLon ? b.sinLon.data() : aws.fallbackSinLon.data();
    double* __restrict tempPtr = aws.nextTemp.data();
    const double* __restrict pressPtr = air.pressure.size() == total ? air.pressure.data() : nullptr;
    const double* __restrict advMoistPtr = aws.advMoist.data();
    const double* __restrict vertMotionPtr = aws.vertMotionGrid.data();
    const double* __restrict eastPtr = air.eastWind.data(), * __restrict northPtr = air.northWind.data();
    const double* __restrict landPtr = air.landMask.data(), * __restrict lakeCoverPtr = air.lakeCover.data();
    const double* __restrict magmaPtr = activeGridPtr(air.magma, total, 0.01);
    const double* __restrict seaIcePtr = activeGridPtr(air.seaIce, total, 0.0);
    double* __restrict nextMoistPtr = aws.nextMoist.data(), * __restrict nextCloudPtr = aws.nextCloud.data();
    double* __restrict nextDustPtr = aws.nextDust.data(), * __restrict precipPtr = air.precipitation.data();
    double* __restrict lakeKgPtr = air.lakeWaterKg.data(), * __restrict snowPtr = air.snowpack.data();
    double* __restrict soilPtr = air.soilMoisture.data(), * __restrict surfPtr = air.surfaceWater.data();

    double globalMaxT = 0.0;
    if (hasOceanWater) {
        for (size_t idx = 0; idx < total; ++idx) globalMaxT = std::max(globalMaxT, tempPtr[idx]);
    }
    const bool globalOceanUnconstrained = hasOceanWater && globalMaxT < 650.0
        && air.waterLedger.oceanMassKg > 10.0 * dt * sphereArea;

    std::vector<MoistureRowTotals> rowTotals(static_cast<size_t>(nLat));
    double runningDeltaOceanKg = 0.0;

    const auto evalMoistureRows = [&](int beginJ, int endJ) {
        std::vector<const PreparedStormPrecip*> rowStorms;
        if (hasActiveStorms) rowStorms.reserve(aws.preparedStorms.size());
        std::array<double, 256 * 5> rowBufStack;
        std::vector<double> rowBufHeap;
        double* rowBuf = nLon <= 256 ? rowBufStack.data() : (rowBufHeap.resize(size_t(nLon) * 5), rowBufHeap.data());
        double* __restrict rowCap = rowBuf, * __restrict rowStorm = rowBuf + nLon;
        double* __restrict rowRawCov = rowBuf + nLon * 2, * __restrict rowSteam = rowBuf + nLon * 3;
        double* __restrict rowLv = rowBuf + nLon * 4;

        for (int j = beginJ; j < endJ; ++j) {
            const double cellArea = b.weight[size_t(j)] * areaScale;
            const double invCellArea = 1.0 / cellArea;
            const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
            const size_t rowBase = size_t(j) * size_t(nLon);

            for (int i = 0; i < nLon; ++i) {
                const double tCell = tempPtr[rowBase + size_t(i)];
                rowCap[i] = vapourCapacity(tCell);
                rowLv[i] = radiation::waterVaporisationHeat(tCell);
            }

            rowStorms.clear();
            if (hasActiveStorms) {
                for (const auto& ps : aws.preparedStorms) {
                    if (sinL >= ps.minSinL && sinL <= ps.maxSinL) rowStorms.push_back(&ps);
                }
            }
            const bool rowHasStorms = !rowStorms.empty();
            if (rowHasStorms) {
                std::fill_n(rowStorm, nLon, 0.0);
                for (const PreparedStormPrecip* ps : rowStorms) {
                    const double px = ps->center.x, py = ps->center.y, cz = sinL * ps->center.z;
                    const double thresh = ps->cosMaxAng;
                    for (int i = 0; i < nLon; ++i) {
                        const double ux = cosL * cosLonPtr[i], uy = cosL * sinLonPtr[i];
                        const double cDot = ux * px + uy * py + cz;
                        if (cDot >= thresh) rowStorm[i] += evalStormPrecipMmH(*ps, {ux, uy, sinL}, cDot);
                    }
                }
                for (int i = 0; i < nLon; ++i) rowStorm[i] *= dtOver3600;
            }

            MoistureRowTotals rt{};
            const auto runColumnBalance = [&](auto oceanUnconstrainedTag) {
                constexpr bool Unconstrained = decltype(oceanUnconstrainedTag)::value;
                for (int i = 0; i < nLon; ++i) {
                    const size_t idx = rowBase + size_t(i);
                    const double tNow = tempPtr[idx], cap = rowCap[i];
                    const double ew = eastPtr[idx], nw = northPtr[idx];
                    const double speed = std::sqrt(ew * ew + nw * nw), evapSpd = std::min(speed, 16.0);
                    const double vertMotion = vertMotionPtr[idx];
                    const double landMask = landPtr[idx], oceanShare = std::clamp(1.0 - landMask, 0.0, 1.0);
                    const double lakeShare = lakeCoverPtr[idx], landShare = landMask - lakeShare;
                    double m = advMoistPtr[idx], snow = snowPtr[idx], soil = soilPtr[idx], surf = surfPtr[idx];
                    double lake = lakeKgPtr[idx], oceanEvapM2 = 0.0, lakeEvapM2 = 0.0;

                    const double magmaHere = magmaPtr ? std::clamp(magmaPtr[idx], 0.0, 1.0) : 0.0;
                    const double waterDemand = 0.90e-6 * (4.8 + 0.35 * evapSpd) * std::max(0.0, 0.87 * cap - m) * dt;
                    const double lavaSteamDemand = magmaHere > 0.01 ? magmaHere * 1.2e-4 * dt : 0.0;
                    if constexpr (Unconstrained) {
                        const double iceLid = seaIcePtr ? (1.0 - 0.90 * std::clamp(seaIcePtr[idx], 0.0, 1.0)) : 1.0;
                        oceanEvapM2 = (waterDemand * iceLid + lavaSteamDemand) * oceanShare;
                        m += oceanEvapM2; rt.oceanM2 -= oceanEvapM2;
                    } else if (hasOceanWater && oceanShare > 0.0) {
                        const double iceLid = seaIcePtr ? (1.0 - 0.90 * std::clamp(seaIcePtr[idx], 0.0, 1.0)) : 1.0;
                        const double oceanEvap = std::min((waterDemand * iceLid + lavaSteamDemand) * oceanShare * cellArea,
                                                          std::max(0.0, air.waterLedger.oceanMassKg + runningDeltaOceanKg + rt.oceanM2 * cellArea));
                        oceanEvapM2 = oceanEvap * invCellArea;
                        m += oceanEvapM2; rt.oceanM2 -= oceanEvapM2;
                    }
                    if (lakeShare > 0.0 && lake > 0.0) {
                        const double lakeEvap = std::min(lake, (waterDemand + lavaSteamDemand) * lakeShare * cellArea);
                        lakeEvapM2 = lakeEvap * invCellArea;
                        m += lakeEvapM2; lake -= lakeEvap;
                    }
                    const double potLand = landShare * 1.4e-7 * (3.0 + 0.35 * evapSpd) * std::max(0.0, cap - m) * dt;
                    const double fromSurf = std::min(surf, potLand);
                    surf -= fromSurf; m += fromSurf;
                    const double fromSoil = std::min(soil, potLand - fromSurf);
                    soil -= fromSoil; m += fromSoil;
                    const double evapM2 = oceanEvapM2 + lakeEvapM2 + fromSurf + fromSoil;

                    const double onsetFrac = std::clamp(0.84 - 0.16 * std::max(0.0, vertMotion), 0.66, 0.88);
                    double condensed = std::max(0.0, m - onsetFrac * cap) * condenseFrac;
                    if (rowHasStorms && rowStorm[i] > 0.0 && m > condensed)
                        condensed += std::min(m - condensed, rowStorm[i]);
                    condensed = std::clamp(condensed, 0.0, m);
                    m -= condensed;
                    precipPtr[idx] = condensed * inv1000Dt;

                    // ECMWF IFS CY46R1 Part IV Eq. 12.24 moist-static-energy latent temperature tendency.
                    const double colP = pressPtr ? std::max(100.0, pressPtr[idx]) : refPressFloor;
                    const double dTLatent = std::clamp((rowLv[i] * (condensed - evapM2) * invCpOverG) / colP, -30.0, 30.0);
                    tempPtr[idx] = std::max(50.0, tNow + dTLatent);

                    rt.oceanM2 += condensed * oceanShare;
                    lake += condensed * lakeShare * cellArea;
                    const double landPrecip = condensed * landShare;
                    const double toSnow = landPrecip * std::clamp((275.15 - tNow) * 0.25, 0.0, 1.0);
                    const double toLiquid = landPrecip - toSnow, soilCapCell = SoilCapKgM2 * landShare;
                    snow += toSnow;
                    const double infil = std::min(toLiquid * 0.65, std::max(0.0, soilCapCell - soil));
                    soil += infil; surf += (toLiquid - infil);

                    const double melt = std::min(snow, std::max(0.0, tNow - 273.15) * meltScale * landShare);
                    snow -= melt;
                    const double meltInfil = std::min(melt * 0.55, std::max(0.0, soilCapCell - soil));
                    soil += meltInfil; surf += (melt - meltInfil);

                    if (hasOceanReturn) {
                        const double runoff = surf * runoffFrac;
                        surf -= runoff; rt.oceanM2 += runoff;
                        const double baseflow = std::max(0.0, soil - 40.0 * landShare) * baseflowFrac;
                        soil -= baseflow; rt.oceanM2 += baseflow;
                    }
                    nextMoistPtr[idx] = m; lakeKgPtr[idx] = lake;
                    snowPtr[idx] = snow; soilPtr[idx] = soil; surfPtr[idx] = surf;
                    rt.lakeKg += lake; rt.vap += m; rt.snow += snow; rt.surf += surf; rt.soil += soil;
                    const double rh = std::clamp(m / std::max(0.1, cap), 0.0, 1.0);
                    const double rhCrit = std::clamp(0.55 - 0.28 * vertMotion, 0.32, 0.86);
                    const double rhFull = std::max(rhCrit + 0.12, onsetFrac + 0.02);
                    rowRawCov[i] = std::clamp((rh - rhCrit) / (rhFull - rhCrit), 0.0, 1.0);
                    rowSteam[i] = (magmaHere > 0.01 && (oceanShare > 0.0 || lakeShare > 0.0)) ? magmaHere : 0.0;
                    const double arid = landShare * std::max(0.0, 1.0 - rh * 1.4);
                    const double spEx = std::max(0.0, speed - 6.0);
                    nextDustPtr[idx] += arid > 0.1 ? dustSrcScale * arid * spEx * spEx : 0.0;
                }
            };
            if (globalOceanUnconstrained) runColumnBalance(std::true_type{});
            else runColumnBalance(std::false_type{});
            for (int i = 0; i < nLon; ++i) {
                const size_t idx = rowBase + size_t(i);
                const double rawCov = rowRawCov[i], rain = precipPtr[idx], magmaSteam = rowSteam[i];
                const double rainBoost = std::clamp(rain * 3.6e6 * 0.22, 0.0, 0.50);
                const double steamBoost = magmaSteam > 0.0 ? std::clamp(0.45 * magmaSteam, 0.0, 0.45) : 0.0;
                const double powCov = rawCov <= 0.0 ? 0.0 : (rawCov >= 1.0 ? 1.0 : core::approx::pow(rawCov, 1.08));
                const double cEq = std::clamp(powCov + rainBoost + steamBoost, 0.0, 1.0);
                const double cAdv = nextCloudPtr[idx];
                const double cFrac = cEq > cAdv
                    ? (steamBoost > 0.0 ? -core::approx::expm1(-dt / std::fma(magmaSteam, 1800.0 - 9.0 * 3600.0, 9.0 * 3600.0)) : cloudGrowFrac)
                    : cloudDecayFrac;
                nextCloudPtr[idx] = std::clamp(cAdv + (cEq - cAdv) * cFrac, 0.0, 1.0);
                nextDustPtr[idx] = std::max(1e-9, nextDustPtr[idx] * (rain > 0.0 ? dustDryDecay * core::approx::exp(dustWashScale * rain) : dustDryDecay));
            }
            rowTotals[size_t(j)] = rt;
            if (!globalOceanUnconstrained) runningDeltaOceanKg += rt.oceanM2 * cellArea;
        }
    };

    if (workers && globalOceanUnconstrained && nLat >= 16) workers->parallelFor(nLat, evalMoistureRows, 4);
    else evalMoistureRows(0, nLat);

    double deltaOceanKg = 0.0, lakeMassKg = 0.0, vapourMassKg = 0.0, snowMassKg = 0.0, surfaceMassKg = 0.0, soilMassKg = 0.0;
    for (int j = 0; j < nLat; ++j) {
        const double cellArea = b.weight[size_t(j)] * areaScale;
        const auto& rt = rowTotals[size_t(j)];
        deltaOceanKg += rt.oceanM2 * cellArea; lakeMassKg += rt.lakeKg;
        vapourMassKg += rt.vap * cellArea; snowMassKg += rt.snow * cellArea;
        surfaceMassKg += rt.surf * cellArea; soilMassKg += rt.soil * cellArea;
    }
    air.waterLedger.oceanMassKg += deltaOceanKg; air.waterLedger.lakeMassKg = lakeMassKg;
    air.waterLedger.vapourMassKg = vapourMassKg; air.waterLedger.snowpackMassKg = snowMassKg;
    air.waterLedger.surfaceMassKg = surfaceMassKg; air.waterLedger.soilMassKg = soilMassKg;
}

} // namespace derivean::weather
