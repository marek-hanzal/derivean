#include "weather/fn/Climate.hpp"
#include "weather/fn/ClimateInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "physics/constant/Earth.hpp"
#include "profile/fn/StepProfile.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/DirectionalOrography.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::weather {

void evaluateClimateGrid(ClimateContext& ctx, const SpectralAir* air,
                         const std::vector<float>* oceanTemperature, core::Workers* workers,
                         std::vector<double>* outDatumTemp,
                         std::span<const SynopticWaterCover> synopticCover) {
    const grid::IcoGrid& grid = *ctx.grid;
    const bool hasWater = ctx.ocean.surfaceWater > 0.0;
    const bool hasFreshwater = ctx.hydrology.freshwaterVolume > 0.0 && !ctx.hydrology.freshwaterLevel.empty();
    const double datum = weatherDatum(ctx.climate);
    // Atmospheric mixture thermodynamics (McBride et al. 2002; Bolton 1980; Emanuel 1994 §4.7;
    // Ding & Pierrehumbert 2016 Eq. 12, credits/atmosphere.md). Shared with glaciology via
    // radiation::environmentalAirState (Peixoto & Oort 1992 Table 12.1 mean RH = 0.77).
    constexpr double WaterVaporGasR = 461.52;          // J/(kg·K)
    constexpr double GlobalMeanPrecipMYr = 1.0;        // m/yr (Trenberth 1998; Peixoto & Oort 1992 Table 7.2)
    constexpr double PrecipTempSensitivity = 0.032;    // 1/K (+3.2%/K radiative-convective limit, Held & Soden 2006)
    constexpr double TerrestrialRecyclingShare = 0.40; // van der Ent et al. (2010), WRR 46, W09525
    const double surfK = std::max(150.0, ctx.climate.surfaceKelvin);
    const auto envAir = radiation::environmentalAirState(
        {ctx.co2Bar * 1.0e5, ctx.oxygenBar * 1.0e5}, ctx.surfacePressurePa, surfK, hasWater);
    const auto& airThermo = envAir.surface;
    const double envLapse = envAir.lapseKelvinPerM;
    const double tropopauseK = ctx.tropopauseKelvin;

    const size_t nCells = size_t(grid.cells);
    const double omega = ctx.mantleOmega > 0.0 ? ctx.mantleOmega : 7.292115e-5;
    const double hadleyRad = std::max(0.02, ocean::hadleyLatitudeRad(omega));
    const std::shared_ptr<const StaticClimateTable> climateTablePtr =
        (grid.cells > 0) ? climateTableFor(grid, hadleyRad, workers) : nullptr;
    const StaticClimateTable* staticTable = climateTablePtr.get();
    const double effHadleyRad = staticTable ? staticTable->hadleyRad : hadleyRad;
    const bool useStaticUpwind = (air == nullptr) && (staticTable != nullptr);
    if (!useStaticUpwind) {
        if (profile::StepProfile* prof = profile::activeProfile())
            prof->dynamicUpwindSteps.fetch_add(1, std::memory_order_relaxed);
    }
    // Clausius-Clapeyron radiative-convective hydrological intensity scaling (Held & Soden 2006;
    // Allen & Ingram 2002) and physical water-vapor scale height H_v = R_v T² / (L_v Γ)
    // (Roe 2005 Eq. 4; Smith & Barstad 2004 Eq. 4; Pierrehumbert 2010 §2.3.5).
    const double thermoPrecipScale = GlobalMeanPrecipMYr *
        core::approx::exp(std::clamp(PrecipTempSensitivity * (ctx.climate.surfaceKelvin - 288.0), -2.5, 2.2));
    const double tMarineFreeze = radiation::seawaterFreezeKelvin(ctx.ocean.salinity);
    const double atmScaleHeightM = std::clamp(airThermo.gasConstantJkgK * surfK / physics::Gravity, 2'500.0, 80'000.0);
    const double latentJkg = std::max(1.0, airThermo.phaseLatentJkg);
    const double vaporScaleHeightM = std::clamp(
        (WaterVaporGasR * surfK * surfK) / (latentJkg * std::max(1.0e-5, envLapse)),
        500.0, atmScaleHeightM);
    const double meanSatPa = std::max(1.0e-3, radiation::saturatedWaterPressurePa(std::clamp(surfK, 150.0, radiation::WaterCriticalKelvin - 1.0)));
    const double ccSlopePerK = std::clamp(latentJkg / (WaterVaporGasR * surfK * surfK), 0.0, 0.15);

    static const auto continentalityTable = [] {
        std::array<double, UpwindSteps + 1> t{};
        for (int s = 0; s <= UpwindSteps; ++s)
            t[size_t(s)] = core::approx::exp(-double(s) / double(UpwindSteps));
        return t;
    }();

    struct ClimateWorkspace {
        std::vector<geometry::Vec3> cellWindDir;
        std::vector<double> cellRefSst;
        std::vector<double> cellMarineHead;
        std::vector<DirectionalOrographyCell> orography;
    };
    static thread_local ClimateWorkspace tlsWs;
    ClimateWorkspace& ws = tlsWs;

    ws.cellMarineHead.assign(nCells, ocean::DryWaterLevel);
    std::span<const DirectionalOrographyCell> orography = ctx.orography;
    if (hasWater) {
        if (orography.size() != nCells) {
            ws.orography = buildDirectionalOrography(
                grid, ctx.topography.elevation, grid, nullptr, ctx.structuralFabric, datum, workers);
            orography = ws.orography;
        }
        if (!useStaticUpwind) ws.cellWindDir.resize(nCells);
        if (oceanTemperature) ws.cellRefSst.resize(nCells);
        const auto buildWind = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const double head = ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i);
                if (!hasFreshwater || head > ctx.hydrology.freshwaterLevel[i]) ws.cellMarineHead[i] = head;
                if (oceanTemperature) {
                    const geometry::Vec3 u = grid.centre[i];
                    const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
                    ws.cellRefSst[i] = ocean::equilibriumOceanSst(cosLat, ctx.climate.surfaceKelvin, ctx.boilingKelvin, ctx.ocean.salinity);
                }
                if (!useStaticUpwind) {
                    const geometry::Vec3 u = grid.centre[i];
                    geometry::Vec3 wDir{};
                    if (air) {
                        const geometry::Vec3 w = sampleSpectralAirWind(*air, u, 850.0);
                        const double spd = length(w);
                        if (spd > 0.35) wDir = w * (1.0 / spd);
                    }
                    if (length(wDir) < 0.5) {
                        if (staticTable) wDir = staticTable->tradeWind[i];
                        else wDir = beltWindDirection(u, hadleyRad);
                    }
                    ws.cellWindDir[i] = wDir;
                }
            }
        };
        if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, buildWind, 256);
        else buildWind(0, grid.cells);
    }

    if (outDatumTemp) outDatumTemp->resize(nCells);
    const auto evalClimate = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const geometry::Vec3 u = grid.centre[i];
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
            const double bed = ctx.topography.elevation[i], alt = bed - datum;
            const bool isWetMarine = ws.cellMarineHead[i] != ocean::DryWaterLevel;

            const UpwindFetch fetch = hasWater
                ? traceUpwindFetch(ctx, i, datum, hasFreshwater, useStaticUpwind, staticTable,
                                   ws.cellWindDir, ws.cellMarineHead, ws.cellRefSst, oceanTemperature, orography)
                : UpwindFetch{.maxUpwindGround = -std::numeric_limits<double>::infinity(), .sourceHead = datum};

            // North (1975) P_2(sin phi) meridional temperature profile (zero area-weighted global mean).
            const double zonalK = ocean::oceanTemperatureForInsolation(cosLat, ctx.climate.surfaceKelvin);
            const double oceanAdvect = hasWater ? (fetch.oceanFetch * fetch.upwindSstAnom) : 0.0;
            const double refK = zonalK + ctx.surfaceThermalResponse * ctx.mantleTemp[i] + oceanAdvect;
            if (outDatumTemp) (*outDatumTemp)[i] = refK;
            if (isWetMarine) {
                ctx.climate.temperature[i] = oceanTemperature ? (*oceanTemperature)[i]
                    : float(ocean::equilibriumOceanSst(cosLat, ctx.climate.surfaceKelvin, ctx.boilingKelvin, ctx.ocean.salinity));
            } else {
                ctx.climate.temperature[i] = float(radiation::airTemperatureAtHeight(refK, envLapse, alt, tropopauseK));
            }

            if (hasWater) {
                // Atmospheric moisture-budget precipitation (Held & Soden 2006; Trenberth 1998, 1999;
                // van der Ent et al. 2010; Roe 2005; Smith & Barstad 2004).
                const double circFactor = staticTable ? staticTable->convergence[i]
                                                      : zonalConvergenceFactor(std::abs(u.z), effHadleyRad);
                const double localSatPa = std::max(1.0e-3, radiation::saturatedWaterPressurePa(
                    std::clamp(zonalK, 150.0, radiation::WaterCriticalKelvin - 1.0)));
                const double zonalMoistureScale = std::sqrt(localSatPa / meanSatPa);
                const double sstEvapScale = fetch.upwindSstAnom == 0.0 ? 1.0
                    : core::approx::exp(0.5 * ccSlopePerK * std::clamp(fetch.upwindSstAnom, -10.0, 10.0));
                const double continentality = continentalityTable[size_t(fetch.landSteps)];
                const double upwindRelief = std::max(0.0, fetch.maxUpwindGround - fetch.sourceHead);
                const geometry::Vec3 wLocal = useStaticUpwind ? staticTable->tradeWind[i] : ws.cellWindDir[i];
                const double dirBlock = orography.size() == nCells ? directionalRidgeBlocking(orography[i], wLocal) : 1.0;
                const double subLiftM = orography.size() == nCells ? directionalSubgridBarrierM(orography[i], u, wLocal) : 0.0;
                const double localRelief = isWetMarine ? 0.0 : (std::max(0.0, bed - fetch.sourceHead) * dirBlock + subLiftM);
                const double rainShadow = upwindRelief > 0.0 ? core::approx::exp(-upwindRelief / vaporScaleHeightM) : 1.0;
                const double moistureSupply = isWetMarine
                    ? sstEvapScale
                    : ((1.0 - TerrestrialRecyclingShare) * fetch.oceanFetch * sstEvapScale
                       + TerrestrialRecyclingShare * continentality) * rainShadow;
                const double orographicFactor = isWetMarine
                    ? 1.0
                    : (1.0 + (-core::approx::expm1(-localRelief / vaporScaleHeightM)) * fetch.oceanFetch);
                const double rain = thermoPrecipScale * zonalMoistureScale * circFactor
                    * moistureSupply * orographicFactor;
                ctx.climate.precipitation[i] = float(std::max(0.0, rain));
            } else {
                ctx.climate.precipitation[i] = 0.0f;
            }
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalClimate, 256);
    else evalClimate(0, grid.cells);

    if (hasWater) diffuseAndClosePrecipitation(ctx, ws.cellMarineHead, omega, tMarineFreeze, workers, synopticCover,
        outDatumTemp ? std::span<const double>(*outDatumTemp) : std::span<const double>{}, datum, envLapse, tropopauseK);
}

void updateMeanRain(ClimateContext& ctx, core::Workers* workers) {
    updateAtmosphericDatum(ctx, workers);
    if (ctx.synopticGrid && ctx.synopticGrid != ctx.grid && ctx.tectonicToSynoptic)
        evaluateClimateOnSynoptic(ctx, nullptr, nullptr, workers);
    else
        evaluateClimateGrid(ctx, nullptr, nullptr, workers);
    if (ctx.ocean.surfaceWater <= 0.0) return;
    const bool hasFreshwater = ctx.hydrology.freshwaterLevel.size() == ctx.topography.elevation.size();
    const double tMarineFreeze = radiation::seawaterFreezeKelvin(ctx.ocean.salinity);
    for (size_t i = 0; i < ctx.topography.elevation.size(); ++i) {
        const double fresh = hasFreshwater ? ctx.hydrology.freshwaterLevel[i] : ocean::DryWaterLevel;
        const double sea = ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i);
        const double temperature = ctx.climate.temperature[i];
        if ((sea > fresh && temperature > tMarineFreeze) ||
            (fresh >= sea && fresh > ctx.topography.elevation[i] && temperature > 273.15)) return;
    }
    std::fill(ctx.climate.precipitation.begin(), ctx.climate.precipitation.end(), 0.0f);
}

void finalizeClimate(ClimateContext& ctx, const SpectralAir* air, core::Workers* workers, double dtSec) {
    std::vector<geometry::Vec3> surfaceWind;
    if (air && !air->eastWind.empty() && ctx.grid) {
        const auto& grid = *ctx.grid;
        surfaceWind.resize(size_t(grid.cells));
        for (int i = 0; i < grid.cells; ++i)
            surfaceWind[size_t(i)] = sampleSpectralAirWind(*air, grid.centre[size_t(i)], 850.0);
    }
    std::vector<double> lavaVolumeM3;
    if (!ctx.crust.magmaticCrust.empty()) {
        lavaVolumeM3.resize(ctx.crust.magmaticCrust.size());
        for (size_t i = 0; i < lavaVolumeM3.size(); ++i) lavaVolumeM3[i] = ctx.crust.magmaticCrust[i].lava.volume;
    }
    const double oceanDtSec = dtSec > 0.0 ? dtSec : ctx.oceanDtSec;
    if (!(oceanDtSec > 0.0)) {
        // Deep-time equilibrium publish (dtSec == 0): clear stale spatial salt memory from any
        // earlier epoch's publishPlanetSurface so deep-time resume is bit-identical to continuous runs.
        ctx.ocean.oceanSalinity.clear();
        ctx.ocean.saltMassKg.clear();
        ctx.ocean.prevMarineDepthM.clear();
    }
    ocean::solveOcean({
        .grid = *ctx.grid, .elevation = ctx.topography.elevation, .ocean = ctx.ocean,
        .freshwaterLevel = ctx.hydrology.freshwaterLevel, .precipitation = ctx.climate.precipitation,
        .magmaShare = ctx.crust.magmaShare, .lavaVolumeM3 = lavaVolumeM3,
        .timeYears = ctx.time, .omega = ctx.mantleOmega,
        .surfaceKelvin = ctx.climate.surfaceKelvin, .boilingKelvin = ctx.boilingKelvin,
        .surfacePressurePa = ctx.surfacePressurePa, .dryGases = {ctx.co2Bar * 1.0e5, ctx.oxygenBar * 1.0e5},
        .dtSec = oceanDtSec, .ledgerSaltKg = ctx.oceanSaltKg,
        .riverRunoffM3Yr = ctx.hydrology.mouthDischargeM3Yr, .ablationMeltM3Yr = ctx.ablationMeltM3Yr,
    }, surfaceWind, workers);
    if (ctx.synopticGrid && ctx.synopticGrid != ctx.grid && ctx.tectonicToSynoptic)
        evaluateClimateOnSynoptic(ctx, air, &ctx.ocean.seaSurfaceTemp, workers);
    else
        evaluateClimateGrid(ctx, air, &ctx.ocean.seaSurfaceTemp, workers);
}

} // namespace derivean::weather
