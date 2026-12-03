// ECEF world sampling and lifecycle (361 lines). Both share the spherical calendar and weather.
#include "ocean/fn/Tsunami.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "weather/fn/Climate.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "weather/constant/Weather.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "tectonics/fn/Crust.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "weather/fn/Climate.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "water/fn/FreshwaterIce.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::sim {
namespace {

constexpr double GravityAccel = physics::Gravity;

void refreshGeoEvents(SphereWorld& world) {
    const double now = world.instant.seconds;
    world.activeEvents = seismology::activeGeoEvents(world.planet, world.geoSites, now);
    world.visibleEruptions.clear();
    volcanism::appendEruptions(world.geoSites, now - volcanism::VolcanicColumnTailSeconds, std::nextafter(now, now + 1.0), world.visibleEruptions);
    if (world.planet.volcanicDeposits) {
        for (auto& event : world.activeEvents)
            if (event.kind == seismology::GeoEventKind::Eruption) event.ventElevationM = volcanism::volcanicMouthElevation(world.planet, event);
        for (auto& event : world.visibleEruptions) event.ventElevationM = volcanism::volcanicMouthElevation(world.planet, event);
    }
}

} // namespace

SphereWorld makeSphereWorld(uint64_t seed, double ageYears, int icoLevel, int spectralT, core::Workers* workers) {
    return makeSphereWorld(evolveSpherePlanet(seed, ageYears, icoLevel, workers), ageYears, spectralT, workers);
}

SphereWorld makeSphereWorld(planet::Planet geology, double ageYears, int spectralT, core::Workers* workers) {
    SphereWorld world;
    world.planet = std::move(geology);
    world.geoSites = seismology::extractGeoSites(world.planet);
    world.air = weather::makeSpectralAir(world.planet, spectralT);
    world.instant = astronomy::Instant{.epoch = astronomy::J2000, .seconds = 86400.0 * 172.0, .age = ageYears};
    world.air.timeSeconds = world.instant.seconds;
    world.sky = astronomy::skyAt(world.instant);
    world.volcanicFlows.initialized = true;
    world.volcanicFlows.solvedSeconds = world.instant.seconds;
    // 3-day nonlinear T42 spin-up in CFL-safe 2-hour steps rolls moisture & vorticity into organic cyclone spirals.
    for (int s = 0; s < 36; ++s) {
        volcanism::advanceVolcanicForcing(world.air, world.planet, world.geoSites, world.instant.seconds, 2.0 * 3600.0);
        volcanism::advanceVolcanicFlows(world, world.instant.seconds + 2.0 * 3600.0, 4096);
        impacts::injectImpactEjectaDustForWindow(world.air, world.planet, world.instant.seconds, 2.0 * 3600.0);
        weather::stepSpectralAir(world.air, world.planet, world.instant, 2.0 * 3600.0, workers);
        world.instant.seconds += 2.0 * 3600.0;
    }
    // Couple live baroclinic SpectralAir winds directly back into ocean gyres, upwelling, SST & climate precipitation.
    if (world.planet.ocean.surfaceWater > 0.0) {
        weather::finalizeClimate(world.planet, &world.air, workers);
        tectonics::updateCrustGeotherm(world.planet, workers);
        weather::syncSpectralAirSurface(world.air, world.planet);
    }
    world.air.timeSeconds = world.instant.seconds;
    world.sky = astronomy::skyAt(world.instant);
    refreshGeoEvents(world);
    world.activeImpacts = impacts::activeImpactEvents(world.planet, world.instant.seconds);
    ocean::updateTsunamis(world);
    return world;
}

bool advanceSphereWorld(SphereWorld& world, double calendarSeconds, int maxAirSteps) {
    if (!std::isfinite(calendarSeconds)) return false;
    constexpr double SecondsPerYear = astronomy::JulianYear;
    const double prev = world.instant.seconds;
    const double target = std::max(prev, calendarSeconds);
    world.instant.seconds = target;
    world.sky = astronomy::skyAt(world.instant);
    bool geologyChanged = false;
    const double dtYears = (target - prev) / SecondsPerYear;
    if (dtYears > 0.0 && stepSpherePlanet(world.planet, dtYears)) {
        weather::syncSpectralAirSurface(world.air, world.planet);
        world.geoSites = seismology::extractGeoSites(world.planet);
        geologyChanged = true;
    }
    // Every path to the same calendar time consumes the same complete weather intervals.
    // Leave partial intervals and any catch-up beyond this call's budget on the calendar.
    const int limit = std::max(0, maxAirSteps);
    for (int done = 0; done < limit && target - world.air.timeSeconds >= WeatherStepSeconds; ++done) {
        const astronomy::Instant sub{.epoch = world.instant.epoch, .seconds = world.air.timeSeconds, .age = world.instant.age};
        volcanism::advanceVolcanicForcing(world.air, world.planet, world.geoSites, sub.seconds, WeatherStepSeconds);
        impacts::injectImpactEjectaDustForWindow(world.air, world.planet, sub.seconds, WeatherStepSeconds);
        weather::stepSpectralAir(world.air, world.planet, sub, WeatherStepSeconds);
    }
    refreshGeoEvents(world);
    world.activeImpacts = impacts::activeImpactEvents(world.planet, world.instant.seconds);
    ocean::updateTsunamis(world, geologyChanged);
    return geologyChanged;
}

geometry::Vec3 findSphereSpawn(const SphereWorld& world, core::Workers* workers) {
    const planet::Planet& planet = world.planet;
    const grid::IcoGrid& grid = *planet.grid;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0;

    auto evalChunk = [&](int32_t begin, int32_t end) -> std::pair<double, int32_t> {
        double chunkBest = -1e30;
        int32_t chunkIdx = begin;
        for (int32_t c = begin; c < end; ++c) {
            const double lat = std::abs(grid.centre[size_t(c)].z);
            if (!hasOcean) {
                // Hadean magma ocean: spawn over a hot glowing magma field near the equator/mid-latitudes.
                const double magma = double(planet.crust.magmaShare[size_t(c)]);
                const double exposed = 700.0 * petrology::primordialMeltExposure(magma);
                const double score = magma * 1200.0 - std::abs(lat - 0.35) * 400.0 - exposed;
                if (score > chunkBest) chunkBest = score, chunkIdx = c;
                continue;
            }
            const double bed = planet.topography.elevation[size_t(c)];
            if (ocean::marineWetAt(planet, size_t(c))) continue;
            double datum = planet.ocean.seaLevel;
            bool nearSea = false;
            double maxDiff = 0;
            const uint8_t deg = grid.degree[size_t(c)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[size_t(c)][k];
                const double head = ocean::marineLevelAt(planet, size_t(nb));
                if (head != ocean::DryWaterLevel && head < bed && (!nearSea || head > datum)) {
                    datum = head;
                    nearSea = true;
                }
                maxDiff = std::max(maxDiff, std::abs(double(planet.topography.elevation[size_t(nb)]) - bed));
            }
            if (bed - datum < -140.0 || bed - datum > 420.0) continue;
            int32_t hint = c;
            const SphereTerrainColumn col = sampleSphereTerrain(planet, grid.centre[size_t(c)], &hint);
            const double realH = col.ground - datum;
            const double minLandH = planet.tectonics.nucleated ? 8.0 : 1.5;
            if (realH < minLandH || realH > 380.0 || col.slope > 0.32 || sphereWaterSurface(col) > col.ground) continue;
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

double sphereWaterSurface(const SphereTerrainColumn& column) {
    const double ocean = column.oceanConnected && column.seaLevel > column.ground ? column.seaLevel : ocean::DryWaterLevel;
    const double fresh = column.freshwaterLevel > column.ground ? column.freshwaterLevel : ocean::DryWaterLevel;
    const double river = column.riverLevel > column.ground ? column.riverLevel : ocean::DryWaterLevel;
    return std::max({ocean, fresh, river});
}

double sphereMarineSurface(const SphereTerrainColumn& column) {
    const double head = column.marinePool ? column.freshwaterLevel
        : column.oceanConnected ? column.seaLevel : ocean::DryWaterLevel;
    return head > column.ground ? head : ocean::DryWaterLevel;
}

SphereSample sampleSphereSurface(const SphereWorld& world, geometry::Vec3 unitDir, int32_t* cellHint) {
    const geometry::Vec3 u = normalized(unitDir);
    const SphereTerrainColumn col = sampleSphereTerrain(world.planet, u, cellHint);
    return sampleSphere(world, u * (geometry::PlanetRadius + col.ground), cellHint, &col);
}

SphereSample sampleSphere(const SphereWorld& world, geometry::Vec3 ecefPos, int32_t* cellHint,
                          const SphereTerrainColumn* precomputedCol) {
    const double r = length(ecefPos);
    const geometry::Vec3 u = r > 1e-12 ? ecefPos * (1.0 / r) : geometry::Vec3{0, 0, 1};
    const double altitude = r - geometry::PlanetRadius;
    const SphereTerrainColumn col = precomputedCol
        ? *precomputedCol
        : sampleSphereTerrain(world.planet, u, cellHint);
    const double airHeight = std::max(altitude, sphereWaterSurface(col));
    const weather::AirSample air = weather::sampleSpectralAirAt(world.air, u, airHeight - weather::weatherDatum(world.planet),
                                             world.activeEvents, world.instant.seconds);
    // Topocentric Sun and Moon directions from ecefPos match sunCoverage() and moonAngularRadius() exactly (DREV-030).
    const geometry::Vec3 sunDir = normalized(world.sky.sun - ecefPos);
    const geometry::Vec3 moonDir = astronomy::moonDirection(world.sky, ecefPos);

    SphereSample s;
    s.unitDir = u;
    s.altitude = altitude;
    s.latitude = core::exact::asin(std::clamp(u.z, -1.0, 1.0));
    s.longitude = core::exact::atan2(u.y, u.x);
    s.groundHeight = col.ground;
    s.rockHeight = col.rock;
    s.seaLevel = world.planet.ocean.seaLevel;
    s.freshwaterLevel = col.freshwaterLevel;
    s.riverLevel = col.riverLevel;
    s.riverVelocity = col.riverVelocity;
    s.riverDischarge = col.riverDischarge;
    const double oceanDepth = col.oceanConnected ? std::max(0.0, world.planet.ocean.seaLevel - col.ground) : 0.0;
    const double inlandLevel = std::max(col.freshwaterLevel, col.riverLevel);
    const double inlandDepth = std::max(0.0, inlandLevel - col.ground);
    s.waterDepth = std::max(oceanDepth, inlandDepth);
    s.geotherm = col.geotherm;
    s.digFloor = col.digFloor;
    s.surface = col.surface;
    s.basement = col.basement;
    const grid::TriangleSample tri = grid::locateTriangle(*world.planet.grid, u, cellHint ? *cellHint : -1);
    const int32_t cell = tri.v[0];
    s.plateVelocity = world.planet.lid.velocity[size_t(cell)];
    s.divergence = grid::sampleField(world.planet.lid.divergence, tri);
    s.mantleTemp = mantle::sampleMantleAt(world.planet.mantle, u).temp;
    s.magmaShare = grid::sampleField(world.planet.crust.magmaShare, tri);
    s.primordialSilicaMassFraction = col.primordialSilicaMassFraction;
    s.volcanicDeposit = col.volcanicDeposit;
    s.dayHours = world.planet.mantle.dayHours;
    const bool inOcean = col.oceanConnected && altitude <= world.planet.ocean.seaLevel;
    const bool inFresh = !inOcean && inlandLevel > col.ground && altitude <= inlandLevel;
    s.material = altitude > col.ground
        ? ((inOcean || inFresh) ? material::Material::Water : material::Material::Air)
        : sphereSolidAt(world.planet, col, u, altitude);

    s.wind = air.wind;
    const double heatFade = col.impactHeatK > 0.0
        ? core::exact::exp(-std::max(0.0, altitude - col.ground) / 35.0)
        : 0.0;
    s.temperature = air.temperature + col.impactHeatK * heatFade;
    s.pressure = air.pressure;
    s.seaLevelPressure = air.seaLevelPressure;
    s.humidity = air.humidity;
    s.precipitation = air.precipitation;
    s.snowShare = air.snowShare;
    s.snowpack = air.snowpack;
    s.soilMoisture = air.soilMoisture;
    s.surfaceWater = air.surfaceWater;
    s.cloudCover = air.cloudCover;
    s.dust = air.dust;
    s.volcanicAshOpticalDepth = air.volcanicAshOpticalDepth;
    const size_t nCells = size_t(world.planet.grid->cells);
    const bool hasOceanFields = world.planet.ocean.surfaceWater > 0.0
                             && world.planet.ocean.seaSurfaceTemp.size() == nCells
                             && world.planet.ocean.oceanCurrent.size() == nCells
                             && world.planet.ocean.oceanUpwelling.size() == nCells;
    const double marineHead = sphereMarineSurface(col);
    const bool overMarine = marineHead != ocean::DryWaterLevel;
    auto marine = tri;
    const bool hasMarineSample = overMarine && ocean::restrictMarineTriangle(world.planet, marineHead, marine);
    if (overMarine && altitude <= marineHead) {
        s.salinity = hasMarineSample && world.planet.ocean.oceanSalinity.size() == nCells
            ? grid::sampleField(world.planet.ocean.oceanSalinity, marine) : world.planet.ocean.salinity;
    }
    if (hasOceanFields && hasMarineSample) {
        const geometry::Vec3 cur = world.planet.ocean.oceanCurrent[size_t(marine.v[0])] * marine.w[0]
                       + world.planet.ocean.oceanCurrent[size_t(marine.v[1])] * marine.w[1]
                       + world.planet.ocean.oceanCurrent[size_t(marine.v[2])] * marine.w[2];
        s.oceanCurrent = cur - u * dot(cur, u);
        s.seaSurfaceTemp = grid::sampleField(world.planet.ocean.seaSurfaceTemp, marine);
        s.oceanUpwelling = grid::sampleField(world.planet.ocean.oceanUpwelling, marine);
        s.seaIce = world.planet.ocean.seaIce.size() == nCells ? std::clamp(grid::sampleField(world.planet.ocean.seaIce, marine), 0.0, 1.0) : 0.0;
    } else {
        s.oceanCurrent = {};
        s.seaSurfaceTemp = hasOceanFields ? grid::sampleField(world.planet.ocean.seaSurfaceTemp, tri) : air.temperature;
        s.oceanUpwelling = 0.0;
        s.seaIce = 0.0;
    }

    if (oceanDepth <= 0.0 && inlandDepth > 0.05) {
        const double meanTempC = world.planet.climate.temperature.size() == nCells
            ? (grid::sampleField(world.planet.climate.temperature, tri) - 273.15)
            : (air.temperature - 273.15);
        const bool running = col.riverLevel > col.ground && col.riverLevel >= col.freshwaterLevel;
        const double flowSpeed = running ? length(col.riverVelocity) : -1.0;
        const FreshwaterIce fIce = freshwaterIceState(
            air.temperature - 273.15, meanTempC, running ? 0.0 : col.riverDischarge, inlandDepth,
            !running && col.marinePool, flowSpeed);
        s.freshwaterIce = fIce.cover;
        s.freshwaterIceThicknessM = fIce.thicknessM;
    }

    s.geoEvents = seismology::summarizeGeoEvents(world.activeEvents, u);
    s.impacts = impacts::summarizeImpacts(world.planet, world.activeImpacts, u);
    s.gravity = u * (-GravityAccel);
    s.sunDir = sunDir;
    s.moonDir = moonDir;
    s.solarIrradiance = insolation(world.sky, u) * volcanism::volcanicSunTransmissionAt(
        world.air, world.visibleEruptions, u, airHeight, sunDir, world.instant.seconds);
    return s;
}

void sampleSphereBlock(const planet::Planet& planet, const geometry::TangentAnchor& anchor,
                       double originX, double originY, double originZ, double step,
                       int countX, int countY, int countZ, material::Material* out) {
    int32_t hint = -1;
    for (int z = 0; z < countZ; ++z) {
        const double lz = originZ + (double(z) + 0.5) * step;
        for (int x = 0; x < countX; ++x) {
            const double lx = originX + (double(x) + 0.5) * step;
            const geometry::Vec3 u = normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
            const SphereTerrainColumn col = sampleSphereTerrain(planet, u, &hint);
            for (int y = 0; y < countY; ++y) {
                const double alt = originY + (double(y) + 0.5) * step;
                out[(size_t(y) * size_t(countZ) + size_t(z)) * size_t(countX) + size_t(x)] =
                    sphereSolidAt(planet, col, u, alt);
            }
        }
    }
}

void sampleSphereBlock(const SphereWorld& world, const geometry::TangentAnchor& anchor,
                       double originX, double originY, double originZ, double step,
                       int countX, int countY, int countZ, material::Material* out) {
    sampleSphereBlock(world.planet, anchor, originX, originY, originZ, step, countX, countY, countZ, out);
}

} // namespace derivean::sim
