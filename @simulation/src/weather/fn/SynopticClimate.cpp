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
    grid::GridField<grid::TectonicTag, uint8_t> tecMarineMask;
    grid::GridField<grid::TectonicTag, uint8_t> tecFreshMask;
    grid::GridField<grid::TectonicTag, double> tecMarineCap;
    grid::GridField<grid::SynopticTag, double> synMarineCap;
    grid::GridField<grid::TectonicTag, double> tecBuf;
    grid::GridField<grid::SynopticTag, double> synBuf;
    grid::GridField<grid::SynopticTag, double> synDatumTemp;
    grid::GridField<grid::SynopticTag, grid::BoolCoverage> wetCov;
    std::vector<SynopticWaterCover> waterCover;
};

void remapFloatToSynoptic(const grid::TypedRemapPlan<grid::TectonicTag, grid::SynopticTag>& plan,
                          grid::GridSpan<grid::TectonicTag, const float> src,
                          grid::GridField<grid::TectonicTag, double>& tecBuf,
                          grid::GridField<grid::SynopticTag, double>& synBuf,
                          std::vector<float>& dst, core::Workers* workers) {
    const size_t nSrc = src.size(), nDst = size_t(plan.forwardCsr().dstCells);
    tecBuf.resize(nSrc);
    synBuf.resize(nDst);
    for (size_t i = 0; i < nSrc; ++i) tecBuf.raw()[i] = double(src.raw()[i]);
    grid::remapAreaDensity(plan, tecBuf.cspan(), synBuf.span(), workers);
    dst.resize(nDst);
    for (size_t j = 0; j < nDst; ++j) dst[j] = float(synBuf.raw()[j]);
}

} // namespace

void evaluateClimateOnSynoptic(ClimateContext& ctx, const SpectralAir* air,
                               const std::vector<float>* oceanTemperature, core::Workers* workers) {
    const grid::IcoGrid& tec = *ctx.grid;
    const grid::IcoGrid& syn = *ctx.synopticGrid;
    const grid::TypedRemapPlan<grid::TectonicTag, grid::SynopticTag>& tecToSyn = *ctx.tectonicToSynoptic;
    const grid::TypedRemapPlan<grid::SynopticTag, grid::TectonicTag> synToTec = tecToSyn.reversed();
    const size_t nTec = size_t(tec.cells), nSyn = size_t(syn.cells);
    const double datum = weatherDatum(ctx.climate);
    const bool hasWater = ctx.ocean.surfaceWater > 0.0;
    const bool hasFresh = ctx.hydrology.freshwaterVolume > 0.0 && ctx.hydrology.freshwaterLevel.size() == nTec;
    const double tMarineFreeze = radiation::seawaterFreezeKelvin(ctx.ocean.salinity);

    static thread_local SynopticClimateScratch tls;
    auto& sc = tls;

    // 1. Project TectonicGrid elevation, mantleTemp, exact marine mask/head, & wet-weighted SST onto SynopticGrid.
    remapFloatToSynoptic(tecToSyn, grid::GridSpan<grid::TectonicTag, const float>{ctx.topography.elevation},
                         sc.tecBuf, sc.synBuf, sc.topography.elevation, workers);
    remapFloatToSynoptic(tecToSyn, grid::GridSpan<grid::TectonicTag, const float>{ctx.mantleTemp},
                         sc.tecBuf, sc.synBuf, sc.mantleTemp, workers);

    sc.tecMarineMask.assign(nTec, 0);
    sc.tecMarineCap.assign(nTec, 0.0);
    sc.tecBuf.assign(nTec, 0.0);
    for (size_t i = 0; i < nTec; ++i) {
        const double head = hasWater ? ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i) : ocean::DryWaterLevel;
        if (head != ocean::DryWaterLevel && (!hasFresh || head > ctx.hydrology.freshwaterLevel[i])) {
            sc.tecMarineMask.raw()[i] = 1;
            sc.tecMarineCap.raw()[i] = tec.area[i];
            sc.tecBuf.raw()[i] = head;
        }
    }

    sc.ocean.seaLevel = ctx.ocean.seaLevel;
    sc.ocean.surfaceWater = ctx.ocean.surfaceWater;
    sc.ocean.salinity = ctx.ocean.salinity;
    sc.ocean.oceanWet.assign(nSyn, 0);
    sc.ocean.marinePoolLevel.assign(nSyn, ocean::DryWaterLevel);
    sc.waterCover.assign(nSyn, SynopticWaterCover{});
    if (hasWater) {
        sc.wetCov.resize(nSyn);
        grid::remapBoolCoverage(tecToSyn, sc.tecMarineMask.cspan(), sc.wetCov.span(), workers);
        sc.synMarineCap.resize(nSyn);
        sc.synBuf.resize(nSyn);
        grid::remapCapacityWeighted(tecToSyn, sc.tecMarineCap.cspan(), sc.tecBuf.cspan(),
                                    sc.synMarineCap.span(), sc.synBuf.span(), workers);
        for (size_t j = 0; j < nSyn; ++j) {
            sc.waterCover[j].marineShare = float(sc.wetCov.raw()[j].share);
            if (sc.wetCov.raw()[j].share >= 0.5) {
                sc.ocean.oceanWet[j] = 1;
                if (sc.synMarineCap.raw()[j] > 0.0 && sc.synBuf.raw()[j] > double(sc.topography.elevation[j]))
                    sc.ocean.marinePoolLevel[j] = sc.synBuf.raw()[j];
            }
        }
    }

    // Wet-area capacity-weighted SST projection excludes dry-cell FreezeTemp sentinels along coastlines.
    const std::vector<float>* synSstPtr = nullptr;
    if (hasWater && oceanTemperature && oceanTemperature->size() == nTec) {
        sc.tecBuf.resize(nTec);
        for (size_t i = 0; i < nTec; ++i) sc.tecBuf.raw()[i] = double((*oceanTemperature)[i]);
        sc.synMarineCap.resize(nSyn);
        sc.synBuf.resize(nSyn);
        grid::remapCapacityWeighted(tecToSyn, sc.tecMarineCap.cspan(), sc.tecBuf.cspan(),
                                    sc.synMarineCap.span(), sc.synBuf.span(), workers);
        sc.synSst.resize(nSyn);
        for (size_t j = 0; j < nSyn; ++j) {
            sc.synSst[j] = float(sc.synMarineCap.raw()[j] > 0.0 ? sc.synBuf.raw()[j] : tMarineFreeze);
            if (sc.synMarineCap.raw()[j] > 0.0) sc.waterCover[j].marineSstK = sc.synSst[j];
        }
        synSstPtr = &sc.synSst;
    }

    // Conservatively project inland standing freshwater area fraction & surface elevation onto
    // SynopticGrid so sub-50% small lakes evaporate proportionally to their true open-water area.
    sc.hydrology.freshwaterVolume = hasFresh ? ctx.hydrology.freshwaterVolume : 0.0;
    sc.hydrology.freshwaterLevel.assign(nSyn, ocean::DryWaterLevel);
    sc.hydrology.freshwaterCellM3.clear();
    if (hasFresh) {
        if (ctx.hydrology.freshwaterCellM3.size() == nTec) {
            sc.hydrology.freshwaterCellM3.resize(nSyn);
            grid::remapExtensive(tecToSyn, ctx.hydrology.freshwaterSpan(),
                                 grid::GridSpan<grid::SynopticTag, double>{sc.hydrology.freshwaterCellM3}, workers);
        }
        sc.tecFreshMask.assign(nTec, 0);
        sc.tecMarineCap.assign(nTec, 0.0);
        sc.tecBuf.assign(nTec, 0.0);
        for (size_t i = 0; i < nTec; ++i) {
            const double level = ctx.hydrology.freshwaterLevel[i];
            const double depth = level - double(ctx.topography.elevation[i]);
            if (!sc.tecMarineMask.raw()[i] && depth > 0.0) {
                sc.tecFreshMask.raw()[i] = 1;
                sc.tecMarineCap.raw()[i] = tec.area[i];
                sc.tecBuf.raw()[i] = level;
            }
        }
        sc.wetCov.resize(nSyn);
        grid::remapBoolCoverage(tecToSyn, sc.tecFreshMask.cspan(), sc.wetCov.span(), workers);
        sc.synMarineCap.resize(nSyn);
        sc.synBuf.resize(nSyn);
        grid::remapCapacityWeighted(tecToSyn, sc.tecMarineCap.cspan(), sc.tecBuf.cspan(),
                                    sc.synMarineCap.span(), sc.synBuf.span(), workers);
        for (size_t j = 0; j < nSyn; ++j) {
            const double fShare = sc.wetCov.raw()[j].share;
            if (fShare > 0.0 && sc.synMarineCap.raw()[j] > 0.0) {
                sc.waterCover[j].freshShare = float(fShare);
                sc.waterCover[j].freshElevM = float(sc.synBuf.raw()[j]);
                if (!sc.ocean.oceanWet[j] && fShare >= 0.5)
                    sc.hydrology.freshwaterLevel[j] = std::max(sc.synBuf.raw()[j], double(sc.topography.elevation[j]) + 1.0e-3);
            }
        }
    }
    sc.climate.surfaceKelvin = ctx.climate.surfaceKelvin;
    sc.climate.weatherDatumM = ctx.climate.weatherDatumM;
    sc.climate.temperature.assign(nSyn, float(ctx.climate.surfaceKelvin));
    sc.climate.precipitation.assign(nSyn, 0.0f);

    sc.orography = buildDirectionalOrography(tec, ctx.topography.elevation, syn, &tecToSyn.forwardCsr(),
                                             ctx.structuralFabric, datum, workers);

    // 2. Run identical climate physics + Backward-Euler moisture IMEX on SynopticGrid, capturing pre-lapse datum refK.
    ClimateContext synCtx{
        &syn, sc.crust, sc.topography, sc.ocean, sc.hydrology, sc.climate, sc.mantleTemp,
        ctx.time, ctx.mantleOmega, ctx.co2Bar, ctx.oxygenBar, ctx.surfacePressurePa,
        ctx.boilingKelvin, ctx.surfaceThermalResponse, ctx.tropopauseKelvin,
        nullptr, sc.orography, nullptr, nullptr,
    };
    evaluateClimateGrid(synCtx, air, synSstPtr, workers, &sc.synDatumTemp.raw(), sc.waterCover);

    // 3. Conservatively remap SynopticGrid precipitation back onto TectonicGrid (Jones 1999).
    sc.synBuf.resize(nSyn);
    sc.tecBuf.resize(nTec);
    for (size_t j = 0; j < nSyn; ++j) sc.synBuf.raw()[j] = double(sc.climate.precipitation[j]);
    grid::remapAreaDensity(synToTec, sc.synBuf.cspan(), sc.tecBuf.span(), workers);
    ctx.climate.precipitation.resize(nTec);
    for (size_t i = 0; i < nTec; ++i) ctx.climate.precipitation[i] = float(std::max(0.0, sc.tecBuf.raw()[i]));

    // 4. Conservatively remap pre-lapse datum air temperature & apply exact local TectonicGrid lapse rate / marine SST.
    const double surfK = std::max(150.0, ctx.climate.surfaceKelvin);
    const auto envAir = radiation::environmentalAirState(
        {ctx.co2Bar * 1.0e5, ctx.oxygenBar * 1.0e5}, ctx.surfacePressurePa, surfK, hasWater);
    const double envLapse = envAir.lapseKelvinPerM;
    grid::remapAreaDensity(synToTec, sc.synDatumTemp.cspan(), sc.tecBuf.span(), workers);
    ctx.climate.temperature.resize(nTec);
    for (size_t i = 0; i < nTec; ++i) {
        if (sc.tecMarineMask.raw()[i]) {
            if (oceanTemperature && oceanTemperature->size() == nTec) {
                ctx.climate.temperature[i] = (*oceanTemperature)[i];
            } else {
                const double cosLat = std::sqrt(std::max(0.0, 1.0 - tec.centre[i].z * tec.centre[i].z));
                ctx.climate.temperature[i] = float(ocean::equilibriumOceanSst(
                    cosLat, ctx.climate.surfaceKelvin, ctx.boilingKelvin, ctx.ocean.salinity));
            }
        } else {
            const double alt = double(ctx.topography.elevation[i]) - datum;
            ctx.climate.temperature[i] = float(radiation::airTemperatureAtHeight(sc.tecBuf.raw()[i], envLapse, alt, ctx.tropopauseKelvin));
        }
    }
}

} // namespace derivean::weather
