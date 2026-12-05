#include "weather/fn/WeatherWater.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "ocean/fn/Marine.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/WeatherGrid.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <utility>

namespace derivean::weather {
namespace {

double takeWaterKg(double& stock, double requestedKg) {
    if (!(requestedKg > 0.0)) return 0.0;
    const double before = stock;
    stock -= std::min(stock, requestedKg);
    // A rounded debit must not overshoot an absolute geological target.
    if (before - stock > requestedKg) stock = std::nextafter(stock, before);
    return before - stock;
}

double takeColumnWaterKg(double& mass, std::vector<double>& columns, double requestedKg) {
    if (mass <= 0.0 || columns.empty() || requestedKg <= 0.0) return 0.0;
    const double before = mass;
    const double taken = takeWaterKg(mass, requestedKg);
    const double retained = mass / before;
    for (double& column : columns) column *= retained;
    return taken;
}

void reserveRunningWater(SpectralAir& air, double target, std::span<const double> lakeTargets) {
    auto& water = air.waterLedger;
    const double wanted = target - water.riverMassKg;
    if (wanted <= 0.0) return;
    double paid = takeWaterKg(water.oceanMassKg, wanted);
    // Live weather can hold part of the condensed runoff supply on land and in
    // active tropospheric vapour. Never convert uncondensed geological steam.
    paid += takeColumnWaterKg(water.surfaceMassKg, air.surfaceWater, wanted - paid);
    paid += takeColumnWaterKg(water.vapourMassKg, air.moisture, wanted - paid);
    paid += takeColumnWaterKg(water.soilMassKg, air.soilMoisture, wanted - paid);
    paid += takeColumnWaterKg(water.snowpackMassKg, air.snowpack, wanted - paid);
    for (size_t i = 0; i < lakeTargets.size() && paid < wanted; ++i) {
        double& lake = air.lakeWaterKg[i];
        paid += takeWaterKg(lake, std::min(wanted - paid, lake - lakeTargets[i]));
    }
    water.riverMassKg += paid;
}

} // namespace

void projectWeatherSurface(SpectralAir& air, const WeatherSurfaceContext& ctx) {
    const auto& b = air.basis;
    const auto& grid = *ctx.grid;
    const bool hasWater = ctx.ocean.surfaceWater > 0.0;
    const bool hasFreshwater = !ctx.hydrology.freshwaterLevel.empty();
    const bool hasSst = hasWater && ctx.ocean.seaSurfaceTemp.size() == size_t(grid.cells);
    const bool hasSeaIce = hasWater && ctx.ocean.seaIce.size() == size_t(grid.cells);
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    if (air.seaSurfaceTemp.size() != total) air.seaSurfaceTemp.assign(total, 271.35);
    if (air.seaIce.size() != total) air.seaIce.assign(total, 0.0);
    const double datum = ctx.weatherDatumM;
    int32_t hint = 0;
    for (int j = 0; j < b.nLat; ++j) {
        for (int i = 0; i < b.nLon; ++i) {
            const double lon = 2.0 * std::numbers::pi * double(i) / b.nLon;
            const geometry::Vec3 u{b.cosLat[j] * core::exact::cos(lon), b.cosLat[j] * core::exact::sin(lon), b.mu[j]};
            const auto tri = grid::locateTriangle(grid, u, hint);
            hint = tri.v[0];
            double marineShare = 0.0, surface = 0.0, marineSst = 0.0, marineIce = 0.0;
            for (int k = 0; k < 3; ++k) {
                const size_t cell = size_t(tri.v[k]);
                double height = ctx.topography.elevation[cell];
                if (hasWater) {
                    const double head = ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, cell);
                    const double freshwater = hasFreshwater ? double(ctx.hydrology.freshwaterLevel[cell]) : ocean::DryWaterLevel;
                    if (head != ocean::DryWaterLevel && head > freshwater) {
                        marineShare += tri.w[k];
                        if (hasSst) marineSst += tri.w[k] * ctx.ocean.seaSurfaceTemp[cell];
                        if (hasSeaIce) marineIce += tri.w[k] * ctx.ocean.seaIce[cell];
                        height = head;
                    } else {
                        height = std::max(height, freshwater);
                    }
                }
                surface += tri.w[k] * (height - datum);
            }
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            const double floorK = air.tropopauseKelvin > 0.0 ? air.tropopauseKelvin : 185.0;
            air.temperature[idx] = radiation::airTemperatureAtHeight(air.temperature[idx], WeatherLapseRate,
                                                                     surface - air.orography[idx], floorK);
            air.orography[idx] = surface;
            air.landMask[idx] = 1.0 - std::clamp(marineShare, 0.0, 1.0);
            double magmaFrac = grid::sampleField(ctx.crust.magmaShare, tri);
            if (ctx.crust.magmaticCrust.size() == size_t(grid.cells)) {
                double lavaFrac = 0.0;
                for (int k = 0; k < 3; ++k) {
                    const size_t cell = size_t(tri.v[k]);
                    const double lavaM = ctx.crust.magmaticCrust[cell].lava.volume / std::max(grid.area[cell], 1.0);
                    lavaFrac += tri.w[k] * std::clamp(lavaM / 10.0, 0.0, 1.0);
                }
                magmaFrac = std::max(magmaFrac, lavaFrac);
            }
            air.magma[idx] = std::clamp(magmaFrac, 0.0, 1.0);
            if (hasSst) air.seaSurfaceTemp[idx] = marineShare > 0.0
                ? marineSst / marineShare : grid::sampleField(ctx.ocean.seaSurfaceTemp, tri);
            air.seaIce[idx] = hasSeaIce && marineShare > 0.0 ? std::clamp(marineIce / marineShare, 0.0, 1.0) : 0.0;
        }
    }
}

WeatherLakes projectWeatherLakes(const SpectralAir& air, const WeatherSurfaceContext& ctx) {
    const auto& b = air.basis;
    const size_t nLon = size_t(b.nLon);
    const size_t total = size_t(b.nLat) * nLon;
    WeatherLakes out{std::vector<double>(total), std::vector<double>(total)};
    if (ctx.hydrology.freshwaterVolume <= 0.0 || ctx.hydrology.freshwaterLevel.empty()) return out;

    const auto edges = weatherBandEdges(b);
    const double stripArea = 2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius / b.nLon;
    const auto& grid = *ctx.grid;
    const bool hasStock = ctx.hydrology.freshwaterCellM3.size() == size_t(grid.cells);
    // Assign each flooded Voronoi cell to one atmospheric band cell by its centre. This keeps
    // the whole lake inventory even when no atmospheric grid node falls inside that lake.
    for (size_t cell = 0; cell < ctx.hydrology.freshwaterLevel.size(); ++cell) {
        const double head = ctx.hydrology.freshwaterLevel[cell];
        const double depth = head - ctx.topography.elevation[cell];
        const double volume = hasStock ? ctx.hydrology.freshwaterCellM3[cell] : std::max(0.0, depth) * grid.area[cell];
        if (volume <= 0.0) continue;
        const geometry::Vec3 u = grid.centre[cell];
        const auto edge = std::upper_bound(edges.begin() + 1, edges.end() - 1, u.z, std::greater<double>{});
        const size_t row = size_t(edge - edges.begin() - 1);
        const auto columns = weatherColumns(b, core::exact::atan2(u.y, u.x));
        const size_t col = columns.eastWeight < 0.5 ? columns.west : columns.east;
        const size_t idx = row * nLon + col;
        // A salt pool can cover a reserved freshwater layer in this cell.
        if (depth > 0.0 && head >= ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, cell)) out.cover[idx] += grid.area[cell] / (b.weight[row] * stripArea);
        out.targetMassKg[idx] += volume * physics::LiquidEquivalentDensity;
    }
    for (double& cover : out.cover) cover = std::min(1.0, cover);
    return out;
}

void syncWeatherLakes(SpectralAir& air, WeatherLakes lakes, std::optional<GeologicalWaterTargets> geology) {
    const size_t cells = lakes.cover.size();
    air.lakeWaterKg.resize(cells, 0.0);
    air.lakeTargetKg.resize(cells, 0.0);
    auto& water = air.waterLedger;
    double supply = 0.0, needed = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        air.landMask[i] = std::max(air.landMask[i], lakes.cover[i]);
        const double delta = lakes.targetMassKg[i] - air.lakeTargetKg[i];
        if (delta > 0.0) needed += delta;
        const double release = lakes.targetMassKg[i] <= 0.0 ? air.lakeWaterKg[i]
            : std::min(air.lakeWaterKg[i], std::max(0.0, -delta));
        air.lakeWaterKg[i] -= release;
        supply += release;
    }
    // A receding lake is part of the liquid supply for the same rock/steam
    // exchange. The remaining budget can then fill lake targets that grew.
    water.oceanMassKg += supply;
    if (geology) {
        const double escapedChange = std::clamp(geology->escapedMassKg - water.escapedMassKg,
            -water.escapedMassKg, water.uncondensedMassKg + water.oceanMassKg);
        const double escapedFromOcean = std::max(0.0, escapedChange - water.uncondensedMassKg);
        water.escapedMassKg += escapedChange;
        water.uncondensedMassKg -= escapedChange - escapedFromOcean;
        water.oceanMassKg -= escapedFromOcean;
        air.condensedReferenceKg -= escapedFromOcean;

        water.oceanMassKg += takeWaterKg(water.riverMassKg, water.riverMassKg - geology->riverMassKg);
        const double interiorChange = std::clamp(geology->interiorMassKg - water.interiorMassKg,
            -water.interiorMassKg, water.uncondensedMassKg + water.oceanMassKg);
        const double fromOcean = std::max(0.0, interiorChange - water.uncondensedMassKg);
        water.interiorMassKg += interiorChange;
        water.uncondensedMassKg -= interiorChange - fromOcean;
        water.oceanMassKg -= fromOcean;
        air.condensedReferenceKg -= fromOcean;
        const double condensed = std::clamp(geology->condensedMassKg - air.condensedReferenceKg,
            -water.oceanMassKg, water.uncondensedMassKg);
        water.uncondensedMassKg -= condensed;
        water.oceanMassKg += condensed;
        air.condensedReferenceKg += condensed;
        reserveRunningWater(air, geology->riverMassKg, lakes.targetMassKg);
    }
    // The geological delta draws from the liquid stock. An unchanged target preserves the local
    // rain/evaporation balance, while cells whose lake disappears release their remaining water.
    const double ocean = water.oceanMassKg;
    const double scale = needed > 0.0 ? std::min(1.0, ocean / needed) : 0.0;
    double added = 0.0, stored = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        const double delta = lakes.targetMassKg[i] - air.lakeTargetKg[i];
        const double fill = scale * std::max(0.0, delta);
        air.lakeWaterKg[i] += fill;
        // Active weather can hold part of the supply. Retain the unapplied
        // adjustment while recording only funded additions to the baseline.
        air.lakeTargetKg[i] = delta <= 0.0 || scale >= 1.0 ? lakes.targetMassKg[i] : air.lakeTargetKg[i] + fill;
        added += fill;
        stored += air.lakeWaterKg[i];
    }
    water.oceanMassKg = std::max(0.0, ocean - added);
    water.lakeMassKg = stored;
    air.lakeCover = std::move(lakes.cover);
}

double liveLakeFillRatio(const SpectralAir& air, geometry::Vec3 unitDir) noexcept {
    const auto& b = air.basis;
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    if (b.nLat <= 0 || b.nLon <= 0 || air.lakeWaterKg.size() != total || air.lakeTargetKg.size() != total)
        return 1.0;
    double edge = 1.0;
    size_t row = size_t(b.nLat - 1);
    for (int j = 0; j + 1 < b.nLat; ++j) {
        edge -= b.weight[size_t(j)];
        if (unitDir.z > edge) { row = size_t(j); break; }
    }
    const auto columns = weatherColumns(b, core::exact::atan2(unitDir.y, unitDir.x));
    const size_t col = columns.eastWeight < 0.5 ? columns.west : columns.east;
    const size_t idx = row * size_t(b.nLon) + col;
    const double target = air.lakeTargetKg[idx];
    if (!(target > 0.0)) return 1.0;
    return std::clamp(air.lakeWaterKg[idx] / target, 0.0, 2.0);
}

} // namespace derivean::weather
