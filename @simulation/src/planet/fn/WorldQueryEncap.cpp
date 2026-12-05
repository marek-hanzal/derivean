#include "planet/fn/WorldQuery.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "terrain/fn/Terrain.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "weather/constant/Weather.hpp"

#include <algorithm>
#include <cmath>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::planet {

WorldSample sampleWorld(const World& world, geometry::Vec3 ecefPos, QueryHint& hint,
                        const terrain::TerrainColumn* precomputedCol) {
    return sampleWorld(world, ecefPos, &hint.token, precomputedCol);
}

WorldSample sampleSurface(const World& world, geometry::Vec3 unitDir, QueryHint& hint) {
    return sampleSurface(world, unitDir, &hint.token);
}

terrain::TerrainColumn samplePlanetTerrain(const Planet& planet, geometry::Vec3 unitDir,
                                           QueryHint* hint, double filterMeters,
                                           const geomorphology::CascadeSampleProvider* cascade,
                                           terrain::TerrainBreakdown* breakdown) {
    return terrain::sampleTerrain(planetTerrainContext(planet, cascade), unitDir,
                                  hint ? &hint->token : nullptr, filterMeters, breakdown);
}

terrain::TerrainColumn samplePlanetTerrain(const World& world, geometry::Vec3 unitDir,
                                           QueryHint* hint, double filterMeters,
                                           terrain::TerrainBreakdown* breakdown) {
    terrain::TerrainColumn col = samplePlanetTerrain(
        world.planet, unitDir, hint, filterMeters, world.cascade.get(), breakdown);
    adjustTerrainColumnForLiveLakes(world, geometry::normalized(unitDir), col);
    return col;
}

double sampleWorldMeanTemperatureK(const World& world, geometry::Vec3 unitDir, QueryHint* hint) {
    const Planet& p = world.planet;
    if (!p.grid || p.climate.temperature.size() != size_t(p.grid->cells)) return p.climate.surfaceKelvin;
    int32_t localHint = hint ? hint->token : -1;
    const grid::TriangleSample tri = grid::locateTriangle(*p.grid, unitDir, localHint);
    if (hint) hint->token = localHint;
    return grid::sampleField(p.climate.temperature, tri);
}

PlanetMacroClimate samplePlanetMacroClimate(const Planet& planet, geometry::Vec3 unitDir, QueryHint* hint) {
    PlanetMacroClimate out{};
    if (!planet.grid) {
        out.temperatureK = planet.climate.surfaceKelvin;
        return out;
    }
    int32_t localHint = hint ? hint->token : -1;
    const grid::TriangleSample tri = grid::locateTriangle(*planet.grid, unitDir, localHint);
    if (hint) hint->token = localHint;
    if (planet.topography.elevation.size() == size_t(planet.grid->cells)) {
        out.elevationM = grid::sampleField(planet.topography.elevation, tri);
    }
    out.temperatureK = planet.climate.temperature.size() == size_t(planet.grid->cells)
        ? grid::sampleField(planet.climate.temperature, tri)
        : planet.climate.surfaceKelvin;
    return out;
}

double samplePlanetMarineSeaIce(const Planet& planet, geometry::Vec3 unitDir, double seaLevel, QueryHint* hint) {
    if (planet.ocean.surfaceWater <= 0.0 || seaLevel < -50000.0 || !planet.grid
        || planet.ocean.seaIce.size() != size_t(planet.grid->cells)) {
        return 0.0;
    }
    int32_t localHint = hint ? hint->token : -1;
    grid::TriangleSample tri = grid::locateTriangle(*planet.grid, unitDir, localHint);
    if (hint) hint->token = localHint;
    if (!ocean::restrictMarineTriangle(planet.ocean, planet.topography.elevation, seaLevel, tri)) return 0.0;
    return std::clamp(grid::sampleField(planet.ocean.seaIce, tri), 0.0, 1.0);
}

tsunami::TsunamiSample sampleWorldTsunami(const World& world, geometry::Vec3 unitDir,
                                          double bedDepthM, double calendarSeconds) {
    if (!world.planet.grid) return {};
    return tsunami::sampleTsunami(world.tsunamis, world.planet.grid.get(), world.planet.ocean,
                                  world.planet.topography.elevation, unitDir, bedDepthM, calendarSeconds);
}

std::vector<tsunami::TsunamiSignal> worldTsunamiSignals(const World& world, geometry::Vec3 unitDir,
                                                        double calendarSeconds, double horizonM) {
    if (!world.planet.grid) return {};
    return tsunami::tsunamiSignals(world.tsunamis, world.planet.grid.get(), world.planet.ocean,
                                   world.planet.topography.elevation, unitDir, calendarSeconds, horizonM);
}

weather::AirSample sampleWorldVolcanicAir(const World& world, geometry::Vec3 unitDir,
                                          double altitudeAboveRadiusM, double calendarSeconds) {
    return volcanism::sampleVolcanicSpectralAir(
        world.air, unitDir, altitudeAboveRadiusM - weather::weatherDatum(world.planet.climate),
        world.activeEvents, calendarSeconds, &world.volcanicFlows);
}

const volcanism::VolcanicDepositSnapshot* activeVolcanicDeposits(const World& world) noexcept {
    return world.volcanicFlows.deposits ? world.volcanicFlows.deposits.get() : world.planet.volcanicDeposits.get();
}

water::WaveForcing computePlanetWaveForcing(
    const Planet& planet, const geometry::TangentAnchor& anchor,
    double eyeX, double eyeZ, double windX, double windZ,
    double seaLevel, double tideHeight,
    double localCurrentX, double localCurrentZ, double localBedDepth) {
    return water::computeWaveForcing(planetTerrainContext(planet), anchor, eyeX, eyeZ, windX, windZ,
                                     seaLevel, tideHeight, localCurrentX, localCurrentZ, localBedDepth);
}

water::WaterFlowGrid buildPlanetWaterFlowGrid(
    const Planet& planet, geometry::Vec3 moonDir, const geometry::TangentAnchor& anchor,
    double centerX, double centerZ, double seaLevel, double tideHeight, double springNeap,
    double windX, double windZ, double calendarSeconds,
    water::WaterFlowTerrain* terrain, core::Workers* pool,
    double refAirTempC, double refElevM) {
    return water::buildWaterFlowGrid(planetTerrainContext(planet), moonDir, anchor, centerX, centerZ,
                                     seaLevel, tideHeight, springNeap, windX, windZ, calendarSeconds,
                                     terrain, pool, refAirTempC, refElevM);
}

geometry::Vec3 findSpawn(const World& world, core::Workers* workers) {
    const Planet& planet = world.planet;
    const grid::IcoGrid& grid = *planet.grid;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0;

    auto evalChunk = [&](int32_t begin, int32_t end) -> std::pair<double, int32_t> {
        double chunkBest = -1e30;
        int32_t chunkIdx = begin;
        for (int32_t c = begin; c < end; ++c) {
            const double lat = std::abs(grid.centre[size_t(c)].z);
            if (!hasOcean) {
                const double magma = double(planet.crust.magmaShare[size_t(c)]);
                const double exposed = 700.0 * petrology::primordialMeltExposure(magma);
                const double score = magma * 1200.0 - std::abs(lat - 0.35) * 400.0 - exposed;
                if (score > chunkBest) chunkBest = score, chunkIdx = c;
                continue;
            }
            const double bed = planet.topography.elevation[size_t(c)];
            if (ocean::marineWetAt(planet.ocean, planet.topography.elevation, size_t(c))) continue;
            double datum = planet.ocean.seaLevel;
            bool nearSea = false;
            double maxDiff = 0;
            const uint8_t deg = grid.degree[size_t(c)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[size_t(c)][k];
                const double head = ocean::marineLevelAt(planet.ocean, planet.topography.elevation, size_t(nb));
                if (head != ocean::DryWaterLevel && head < bed && (!nearSea || head > datum)) {
                    datum = head;
                    nearSea = true;
                }
                maxDiff = std::max(maxDiff, std::abs(double(planet.topography.elevation[size_t(nb)]) - bed));
            }
            if (bed - datum < -140.0 || bed - datum > 420.0) continue;
            int32_t hint = c;
            const terrain::TerrainColumn col = terrain::sampleTerrain(planetTerrainContext(planet), grid.centre[size_t(c)], &hint);
            const double realH = col.ground - datum;
            const double minLandH = planet.tectonics.nucleated ? 8.0 : 1.5;
            if (realH < minLandH || realH > 380.0 || col.slope > 0.32 || terrain::waterSurface(col) > col.ground) continue;
            const double prec = double(planet.climate.precipitation[size_t(c)]);
            const double temp = double(planet.climate.temperature[size_t(c)]);
            const double lush = std::clamp((prec - 0.35) / 0.65, 0.0, 1.0);
            const double mild = core::exact::exp(-core::exact::pow((temp - 289.0) / 14.0, 2.0));
            const double lowBonus = core::exact::exp(-core::exact::pow((realH - 75.0) / 120.0, 2.0));
            const double flatBonus = std::max(0.0, 1.0 - col.slope * 3.0) * 140.0;
            const double score = (nearSea ? 650.0 : 0.0) + std::min(maxDiff, 850.0) * 0.75
                               + lush * 320.0 + mild * 240.0 + lowBonus * 180.0 + flatBonus
                               - std::abs(lat - 0.52) * 700.0;
            if (score > chunkBest) chunkBest = score, chunkIdx = c;
        }
        return {chunkBest, chunkIdx};
    };

    int32_t best = 0;
    double bestScore = -1e30;
    if (workers && grid.cells >= 4096) {
        constexpr int32_t Chunk = 1024;
        const int numChunks = (grid.cells + Chunk - 1) / Chunk;
        std::vector<std::pair<double, int32_t>> results(size_t(numChunks), {-1e30, 0});
        workers->parallelFor(numChunks, [&](int cb, int ce) {
            for (int ch = cb; ch < ce; ++ch) {
                const int32_t start = int32_t(ch) * Chunk;
                const int32_t stop = std::min(grid.cells, start + Chunk);
                results[size_t(ch)] = evalChunk(start, stop);
            }
        }, 1);
        for (const auto& [sc, idx] : results) {
            if (sc > bestScore) bestScore = sc, best = idx;
        }
    } else {
        std::tie(bestScore, best) = evalChunk(0, grid.cells);
    }
    if (bestScore < -1e29 && hasOcean) {
        double bestH = -1e30;
        for (int32_t c = 0; c < grid.cells; ++c) {
            const double h = double(planet.topography.elevation[size_t(c)]) - planet.ocean.seaLevel;
            if (h > bestH) bestH = h, best = c;
        }
    }
    return grid.centre[size_t(best)];
}

} // namespace derivean::planet
