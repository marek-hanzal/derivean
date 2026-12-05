// Stage D SynopticGrid atmospheric climate split: conservatively aggregates TectonicGrid fields
// onto SynopticGrid via Jones (1999) spherical Voronoi overlaps, builds Leung & Ghan (1998)
// directional subgrid orography, solves upwind fetch & Backward-Euler moisture IMEX on SynopticGrid,
// and conservatively remaps precipitation & pre-lapse datum temperature back to TectonicGrid.
#include "weather/fn/ClimateInternal.hpp"

#include "grid/fn/GridRemap.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/DirectionalOrography.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::weather {
namespace {

struct SynopticClimateScratch {
    tectonics::CrustState crust;
    isostasy::TopographyState topography;
    ocean::OceanState ocean;
    hydrology::HydrologyState hydrology;
    ClimateState climate;
    std::vector<float> mantleTemp;
    std::vector<float> synSst;
    std::vector<DirectionalOrographyCell> orography;
    std::vector<uint8_t> tecMarineMask;
    std::vector<uint8_t> tecFreshMask;
    std::vector<double> tecMarineCap;
    std::vector<double> synMarineCap;
    std::vector<double> tecBuf;
    std::vector<double> synBuf;
    std::vector<double> synDatumTemp;
    std::vector<grid::BoolCoverage> wetCov;
};

void remapFloatToSynoptic(const grid::RemapOverlapCsr& map, std::span<const float> src,
                          std::vector<double>& tecBuf, std::vector<double>& synBuf,
                          std::vector<float>& dst, core::Workers* workers) {
    const size_t nSrc = src.size(), nDst = map.dstCells;
    tecBuf.resize(nSrc);
    synBuf.resize(nDst);
    for (size_t i = 0; i < nSrc; ++i) tecBuf[i] = double(src[i]);
    grid::remapAreaDensityRaw(map, tecBuf, synBuf, workers);
    dst.resize(nDst);
    for (size_t j = 0; j < nDst; ++j) dst[j] = float(synBuf[j]);
}

} // namespace

void evaluateClimateOnSynoptic(ClimateContext& ctx, const SpectralAir* air,
                               const std::vector<float>* oceanTemperature, core::Workers* workers) {
    const grid::IcoGrid& tec = *ctx.grid;
    const grid::IcoGrid& syn = *ctx.synopticGrid;
    const grid::RemapPlan& plan = *ctx.tectonicToSynoptic;
    const size_t nTec = size_t(tec.cells), nSyn = size_t(syn.cells);
    const double datum = weatherDatum(ctx.climate);
    const bool hasWater = ctx.ocean.surfaceWater > 0.0;
    const bool hasFresh = ctx.hydrology.freshwaterVolume > 0.0 && ctx.hydrology.freshwaterLevel.size() == nTec;
    const double tMarineFreeze = radiation::seawaterFreezeKelvin(ctx.ocean.salinity);

    static thread_local SynopticClimateScratch tls;
    auto& sc = tls;

    // 1. Project TectonicGrid elevation, mantleTemp, exact marine mask/head, & wet-weighted SST onto SynopticGrid.
    remapFloatToSynoptic(plan.srcToDst, ctx.topography.elevation, sc.tecBuf, sc.synBuf,
                         sc.topography.elevation, workers);
    remapFloatToSynoptic(plan.srcToDst, ctx.mantleTemp, sc.tecBuf, sc.synBuf, sc.mantleTemp, workers);

    sc.tecMarineMask.assign(nTec, 0);
    sc.tecMarineCap.assign(nTec, 0.0);
    sc.tecBuf.assign(nTec, 0.0);
    for (size_t i = 0; i < nTec; ++i) {
        const double head = hasWater ? ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i) : ocean::DryWaterLevel;
        if (head != ocean::DryWaterLevel && (!hasFresh || head > ctx.hydrology.freshwaterLevel[i])) {
            sc.tecMarineMask[i] = 1;
            sc.tecMarineCap[i] = tec.area[i];
            sc.tecBuf[i] = head;
        }
    }

    sc.ocean.seaLevel = ctx.ocean.seaLevel;
    sc.ocean.surfaceWater = ctx.ocean.surfaceWater;
    sc.ocean.salinity = ctx.ocean.salinity;
    sc.ocean.oceanWet.assign(nSyn, 0);
    sc.ocean.marinePoolLevel.assign(nSyn, ocean::DryWaterLevel);
    if (hasWater) {
        sc.wetCov.resize(nSyn);
        grid::remapBoolCoverageRaw(plan.srcToDst, sc.tecMarineMask, sc.wetCov, workers);
        sc.synMarineCap.resize(nSyn);
        sc.synBuf.resize(nSyn);
        grid::remapCapacityWeightedRaw(plan.srcToDst, sc.tecMarineCap, sc.tecBuf, sc.synMarineCap, sc.synBuf, workers);
        for (size_t j = 0; j < nSyn; ++j) {
            if (sc.wetCov[j].share >= 0.5) {
                sc.ocean.oceanWet[j] = 1;
                if (sc.synMarineCap[j] > 0.0 && sc.synBuf[j] > double(sc.topography.elevation[j]))
                    sc.ocean.marinePoolLevel[j] = sc.synBuf[j];
            }
        }
    }

    // Wet-area capacity-weighted SST projection excludes dry-cell FreezeTemp sentinels along coastlines.
    const std::vector<float>* synSstPtr = nullptr;
    if (hasWater && oceanTemperature && oceanTemperature->size() == nTec) {
        sc.tecBuf.resize(nTec);
        for (size_t i = 0; i < nTec; ++i) sc.tecBuf[i] = double((*oceanTemperature)[i]);
        sc.synMarineCap.resize(nSyn);
        sc.synBuf.resize(nSyn);
        grid::remapCapacityWeightedRaw(plan.srcToDst, sc.tecMarineCap, sc.tecBuf, sc.synMarineCap, sc.synBuf, workers);
        sc.synSst.resize(nSyn);
        for (size_t j = 0; j < nSyn; ++j)
            sc.synSst[j] = float(sc.synMarineCap[j] > 0.0 ? sc.synBuf[j] : tMarineFreeze);
        synSstPtr = &sc.synSst;
    }

    // Conservatively project inland standing freshwater onto SynopticGrid so inland open-water
    // evaporation and freshwater fetch work in split mode without zeroing inland seas/lakes.
    sc.hydrology.freshwaterVolume = hasFresh ? ctx.hydrology.freshwaterVolume : 0.0;
    sc.hydrology.freshwaterLevel.assign(nSyn, ocean::DryWaterLevel);
    sc.hydrology.freshwaterCellM3.clear();
    if (hasFresh) {
        if (ctx.hydrology.freshwaterCellM3.size() == nTec) {
            sc.hydrology.freshwaterCellM3.resize(nSyn);
            grid::remapExtensiveRaw(plan.srcToDst, ctx.hydrology.freshwaterCellM3,
                                    sc.hydrology.freshwaterCellM3, workers);
        }
        sc.tecFreshMask.assign(nTec, 0);
        sc.tecMarineCap.assign(nTec, 0.0);
        sc.tecBuf.assign(nTec, 0.0);
        for (size_t i = 0; i < nTec; ++i) {
            const double depth = ctx.hydrology.freshwaterLevel[i] - double(ctx.topography.elevation[i]);
            if (!sc.tecMarineMask[i] && depth > 0.0) {
                sc.tecFreshMask[i] = 1;
                sc.tecMarineCap[i] = tec.area[i];
                sc.tecBuf[i] = depth;
            }
        }
        sc.wetCov.resize(nSyn);
        grid::remapBoolCoverageRaw(plan.srcToDst, sc.tecFreshMask, sc.wetCov, workers);
        sc.synMarineCap.resize(nSyn);
        sc.synBuf.resize(nSyn);
        grid::remapCapacityWeightedRaw(plan.srcToDst, sc.tecMarineCap, sc.tecBuf,
                                       sc.synMarineCap, sc.synBuf, workers);
        for (size_t j = 0; j < nSyn; ++j) {
            if (!sc.ocean.oceanWet[j] && sc.wetCov[j].share >= 0.5 && sc.synMarineCap[j] > 0.0) {
                sc.hydrology.freshwaterLevel[j] = double(sc.topography.elevation[j])
                                                + std::max(sc.synBuf[j], 1.0e-3);
            }
        }
    }
    sc.climate.surfaceKelvin = ctx.climate.surfaceKelvin;
    sc.climate.weatherDatumM = ctx.climate.weatherDatumM;
    sc.climate.temperature.assign(nSyn, float(ctx.climate.surfaceKelvin));
    sc.climate.precipitation.assign(nSyn, 0.0f);

    sc.orography = buildDirectionalOrography(tec, ctx.topography.elevation, syn, &plan.srcToDst,
                                             ctx.structuralFabric, datum, workers);

    // 2. Run identical climate physics + Backward-Euler moisture IMEX on SynopticGrid, capturing pre-lapse datum refK.
    ClimateContext synCtx{
        &syn, sc.crust, sc.topography, sc.ocean, sc.hydrology, sc.climate, sc.mantleTemp,
        ctx.time, ctx.mantleOmega, ctx.co2Bar, ctx.oxygenBar, ctx.surfacePressurePa,
        ctx.boilingKelvin, ctx.surfaceThermalResponse, ctx.tropopauseKelvin,
        nullptr, sc.orography, nullptr, nullptr,
    };
    evaluateClimateGrid(synCtx, air, synSstPtr, workers, &sc.synDatumTemp);

    // 3. Conservatively remap SynopticGrid precipitation back onto TectonicGrid (Jones 1999).
    sc.synBuf.resize(nSyn);
    sc.tecBuf.resize(nTec);
    for (size_t j = 0; j < nSyn; ++j) sc.synBuf[j] = double(sc.climate.precipitation[j]);
    grid::remapAreaDensityRaw(plan.dstToSrc, sc.synBuf, sc.tecBuf, workers);
    ctx.climate.precipitation.resize(nTec);
    for (size_t i = 0; i < nTec; ++i) ctx.climate.precipitation[i] = float(std::max(0.0, sc.tecBuf[i]));

    // 4. Conservatively remap pre-lapse datum air temperature & apply exact local TectonicGrid lapse rate / marine SST.
    const double surfK = std::max(150.0, ctx.climate.surfaceKelvin);
    const auto envAir = radiation::environmentalAirState(
        {ctx.co2Bar * 1.0e5, ctx.oxygenBar * 1.0e5}, ctx.surfacePressurePa, surfK, hasWater);
    const double envLapse = envAir.lapseKelvinPerM;
    grid::remapAreaDensityRaw(plan.dstToSrc, sc.synDatumTemp, sc.tecBuf, workers);
    ctx.climate.temperature.resize(nTec);
    for (size_t i = 0; i < nTec; ++i) {
        if (sc.tecMarineMask[i]) {
            if (oceanTemperature && oceanTemperature->size() == nTec) {
                ctx.climate.temperature[i] = (*oceanTemperature)[i];
            } else {
                const double cosLat = std::sqrt(std::max(0.0, 1.0 - tec.centre[i].z * tec.centre[i].z));
                ctx.climate.temperature[i] = float(ocean::equilibriumOceanSst(
                    cosLat, ctx.climate.surfaceKelvin, ctx.boilingKelvin, ctx.ocean.salinity));
            }
        } else {
            const double alt = double(ctx.topography.elevation[i]) - datum;
            ctx.climate.temperature[i] = float(radiation::airTemperatureAtHeight(sc.tecBuf[i], envLapse, alt, ctx.tropopauseKelvin));
        }
    }
}

} // namespace derivean::weather
