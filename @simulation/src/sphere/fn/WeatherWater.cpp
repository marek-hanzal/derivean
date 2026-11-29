#include "sphere/fn/WeatherWater.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/constant/Sphere.hpp"
#include "sphere/constant/Weather.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/WeatherGrid.hpp"

#include <utility>

namespace derivean::sim {

void projectWeatherSurface(SpectralAir& air, const SpherePlanet& planet) {
    const auto& b = air.basis;
    const auto& grid = *planet.grid;
    const bool hasWater = planet.surfaceWater > 0.0;
    const bool hasSst = hasWater && planet.seaSurfaceTemp.size() == size_t(grid.cells);
    const bool hasSeaIce = hasWater && planet.seaIce.size() == size_t(grid.cells);
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    if (air.seaSurfaceTemp.size() != total) air.seaSurfaceTemp.assign(total, 271.35);
    if (air.seaIce.size() != total) air.seaIce.assign(total, 0.0);
    const double datum = weatherDatum(planet);
    int32_t hint = 0;
    for (int j = 0; j < b.nLat; ++j) {
        for (int i = 0; i < b.nLon; ++i) {
            const double lon = 2.0 * std::numbers::pi * double(i) / b.nLon;
            const Vec3 u{b.cosLat[j] * exact::cos(lon), b.cosLat[j] * exact::sin(lon), b.mu[j]};
            const auto tri = locateTriangle(grid, u, hint);
            hint = tri.v[0];
            double ocean = 0.0, surface = 0.0;
            for (int k = 0; k < 3; ++k) {
                const size_t cell = size_t(tri.v[k]);
                double height = planet.elevation[cell];
                if (hasWater) {
                    const bool sea = planet.oceanWet.empty() ? height <= datum : planet.oceanWet[cell] != 0;
                    if (sea) {
                        ocean += tri.w[k];
                        height = datum;
                    } else {
                        if (!planet.freshwaterLevel.empty()) height = std::max(height, double(planet.freshwaterLevel[cell]));
                        if (!planet.marinePoolLevel.empty()) height = std::max(height, planet.marinePoolLevel[cell]);
                    }
                }
                surface += tri.w[k] * (height - datum);
            }
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            air.temperature[idx] -= WeatherLapseRate * (surface - air.orography[idx]);
            air.orography[idx] = surface;
            air.landMask[idx] = 1.0 - std::clamp(ocean, 0.0, 1.0);
            air.magma[idx] = std::clamp(sampleField(planet.magmaShare, tri), 0.0, 1.0);
            if (hasSst) air.seaSurfaceTemp[idx] = sampleField(planet.seaSurfaceTemp, tri);
            air.seaIce[idx] = hasSeaIce ? std::clamp(sampleField(planet.seaIce, tri), 0.0, 1.0) : 0.0;
        }
    }
}

WeatherLakes projectWeatherLakes(const SpectralAir& air, const SpherePlanet& planet) {
    const auto& b = air.basis;
    const size_t nLon = size_t(b.nLon);
    const size_t total = size_t(b.nLat) * nLon;
    WeatherLakes out{std::vector<double>(total), std::vector<double>(total)};
    if (planet.freshwaterVolume <= 0.0 || planet.freshwaterLevel.empty()) return out;

    const auto edges = weatherBandEdges(b);
    const double stripArea = 2.0 * std::numbers::pi * PlanetRadius * PlanetRadius / b.nLon;
    const auto& grid = *planet.grid;
    // Assign each flooded Voronoi cell to one atmospheric band cell by its centre. This keeps
    // the whole lake inventory even when no atmospheric grid node falls inside that lake.
    for (size_t cell = 0; cell < planet.freshwaterLevel.size(); ++cell) {
        const double depth = double(planet.freshwaterLevel[cell]) - planet.elevation[cell];
        if (depth <= 0.0) continue;
        const Vec3 u = grid.centre[cell];
        const auto edge = std::upper_bound(edges.begin() + 1, edges.end() - 1, u.z, std::greater<double>{});
        const size_t row = size_t(edge - edges.begin() - 1);
        const auto columns = weatherColumns(b, exact::atan2(u.y, u.x));
        const size_t col = columns.eastWeight < 0.5 ? columns.west : columns.east;
        const size_t idx = row * nLon + col;
        out.cover[idx] += grid.area[cell] / (b.weight[row] * stripArea);
        out.targetMassKg[idx] += depth * grid.area[cell] * WeatherWaterDensity;
    }
    for (double& cover : out.cover) cover = std::min(1.0, cover);
    return out;
}

void syncWeatherLakes(SpectralAir& air, WeatherLakes lakes) {
    const size_t cells = lakes.cover.size();
    air.lakeWaterKg.resize(cells, 0.0);
    air.lakeTargetKg.resize(cells, 0.0);
    auto& ledger = air.waterLedger;
    double supply = 0.0, needed = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        air.landMask[i] = std::max(air.landMask[i], lakes.cover[i]);
        const double delta = lakes.targetMassKg[i] - air.lakeTargetKg[i];
        if (delta > 0.0) needed += delta;
        const double release = lakes.cover[i] == 0.0 ? air.lakeWaterKg[i]
            : std::min(air.lakeWaterKg[i], std::max(0.0, -delta));
        air.lakeWaterKg[i] -= release;
        supply += release;
    }
    // The geological delta draws from the liquid stock. An unchanged target preserves the local
    // rain/evaporation balance, while cells whose lake disappears release their remaining water.
    const double ocean = ledger.oceanMassKg + supply;
    const double scale = needed > 0.0 ? std::min(1.0, ocean / needed) : 0.0;
    double added = 0.0, stored = 0.0;
    for (size_t i = 0; i < cells; ++i) {
        const double fill = scale * std::max(0.0, lakes.targetMassKg[i] - air.lakeTargetKg[i]);
        air.lakeWaterKg[i] += fill;
        added += fill;
        stored += air.lakeWaterKg[i];
    }
    ledger.oceanMassKg = std::max(0.0, ocean - added);
    ledger.lakeMassKg = stored;
    air.lakeCover = std::move(lakes.cover);
    air.lakeTargetKg = std::move(lakes.targetMassKg);
}

} // namespace derivean::sim
