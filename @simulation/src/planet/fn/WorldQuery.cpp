#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"

#include "astronomy/fn/Place.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "physics/constant/Earth.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "terrain/fn/Terrain.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "water/fn/FreshwaterIce.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "weather/fn/WeatherWater.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::planet {
namespace {

constexpr double GravityAccel = physics::Gravity;

} // namespace

void adjustTerrainColumnForLiveLakes(const World& world, geometry::Vec3 unitDir,
                                     terrain::TerrainColumn& col) noexcept {
    if (col.marinePool || !(col.freshwaterLevel > col.ground) || world.air.lakeTargetKg.empty()) return;
    const double fill = weather::liveLakeFillRatio(world.air, unitDir);
    if (fill <= 1.0e-12) {
        col.freshwaterLevel = ocean::DryWaterLevel;
    } else if (fill != 1.0) {
        col.freshwaterLevel = col.ground + (col.freshwaterLevel - col.ground) * fill;
    }
}

WorldSample sampleSurface(const World& world, geometry::Vec3 unitDir, int32_t* cellHint) {
    const geometry::Vec3 u = normalized(unitDir);
    terrain::TerrainColumn col = terrain::sampleTerrain(planetTerrainContext(world), u, cellHint);
    adjustTerrainColumnForLiveLakes(world, u, col);
    return sampleWorld(world, u * (geometry::PlanetRadius + col.ground), cellHint, &col);
}

WorldSample sampleWorld(const World& world, geometry::Vec3 ecefPos, int32_t* cellHint,
                        const terrain::TerrainColumn* precomputedCol) {
    const double r = length(ecefPos);
    const geometry::Vec3 u = r > 1e-12 ? ecefPos * (1.0 / r) : geometry::Vec3{0, 0, 1};
    const double altitude = r - geometry::PlanetRadius;
    terrain::TerrainColumn col = precomputedCol
        ? *precomputedCol
        : terrain::sampleTerrain(planetTerrainContext(world), u, cellHint);
    if (!precomputedCol) adjustTerrainColumnForLiveLakes(world, u, col);
    const double airHeight = std::max(altitude, terrain::waterSurface(col));
    const weather::AirSample air = volcanism::sampleVolcanicSpectralAir(world.air, u, airHeight - weather::weatherDatum(world.planet.climate),
                                             world.activeEvents, world.instant.seconds, &world.volcanicFlows);
    // Topocentric Sun and Moon directions from ecefPos match sunCoverage() and moonAngularRadius() exactly (DREV-030).
    const geometry::Vec3 sunDir = normalized(world.sky.sun - ecefPos);
    const geometry::Vec3 moonDir = astronomy::moonDirection(world.sky, ecefPos);

    WorldSample s;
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
        : terrain::solidAt(col, u, altitude);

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
    const double marineHead = terrain::marineSurface(col);
    const bool overMarine = marineHead != ocean::DryWaterLevel;
    auto marine = tri;
    const bool hasMarineSample = overMarine && ocean::restrictMarineTriangle(world.planet.ocean, world.planet.topography.elevation, marineHead, marine);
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
        const water::FreshwaterIce fIce = water::freshwaterIceState(
            air.temperature - 273.15, meanTempC, running ? 0.0 : col.riverDischarge, inlandDepth,
            !running && col.marinePool, flowSpeed);
        s.freshwaterIce = fIce.cover;
        s.freshwaterIceThicknessM = fIce.thicknessM;
    }

    s.geoEvents = seismology::summarizeGeoEvents(world.activeEvents, u);
    s.impacts = impacts::summarizeImpacts(planetImpactView(world.planet), world.activeImpacts, u);
    s.gravity = u * (-GravityAccel);
    s.sunDir = sunDir;
    s.moonDir = moonDir;
    s.solarIrradiance = insolation(world.sky, u) * volcanism::volcanicSunTransmissionAt(
        world.air, world.visibleEruptions, u, airHeight, sunDir, world.instant.seconds);
    return s;
}

void sampleBlock(const Planet& planet, const geometry::TangentAnchor& anchor,
                 double originX, double originY, double originZ, double step,
                 int countX, int countY, int countZ, material::Material* out,
                 const geomorphology::CascadeSampleProvider* cascade) {
    const terrain::TerrainContext ctx = planetTerrainContext(planet, cascade);
    int32_t hint = -1;
    for (int z = 0; z < countZ; ++z) {
        const double lz = originZ + (double(z) + 0.5) * step;
        for (int x = 0; x < countX; ++x) {
            const double lx = originX + (double(x) + 0.5) * step;
            const geometry::Vec3 u = normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
            const terrain::TerrainColumn col = terrain::sampleTerrain(ctx, u, &hint);
            for (int y = 0; y < countY; ++y) {
                const double alt = originY + (double(y) + 0.5) * step;
                out[(size_t(y) * size_t(countZ) + size_t(z)) * size_t(countX) + size_t(x)] =
                    terrain::solidAt(col, u, alt);
            }
        }
    }
}

void sampleBlock(const World& world, const geometry::TangentAnchor& anchor,
                 double originX, double originY, double originZ, double step,
                 int countX, int countY, int countZ, material::Material* out) {
    sampleBlock(world.planet, anchor, originX, originY, originZ, step, countX, countY, countZ, out, world.cascade.get());
}

} // namespace derivean::planet
