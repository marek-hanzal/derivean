#include "water/fn/WaterFlowInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/fn/Frame.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::water {

WaterFlowGrid buildWaterFlowGrid(
    const planet::Planet& planet,
    geometry::Vec3 moonDir,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double seaLevel,
    double tideHeight,
    double springNeap,
    double windX,
    double windZ,
    double calendarSeconds,
    WaterFlowTerrain* terrain,
    core::Workers* pool,
    double refAirTempC,
    double refElevM) {
    WaterFlowGrid g{};
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && seaLevel > -50000.0;
    const bool hasRetainedSea = !hasOcean && planet.ocean.surfaceWater > 0.0 &&
        std::any_of(planet.ocean.marinePoolLevel.begin(), planet.ocean.marinePoolLevel.end(),
                    [](double height) { return height != ocean::DryWaterLevel; });
    if (!hasOcean && !hasRetainedSea && !planet.riverWater &&
        std::none_of(planet.hydrology.freshwaterLevel.begin(), planet.hydrology.freshwaterLevel.end(),
                     [](double height) { return height > -50000.0; })) return g;
    const int n = WaterFlowGridSize;
    const size_t cells = size_t(n) * size_t(n);
    g.size = n;
    g.cell = 8.0;
    g.originX = std::floor(centerX / g.cell) * g.cell - 0.5 * double(n) * g.cell;
    g.originZ = std::floor(centerZ / g.cell) * g.cell - 0.5 * double(n) * g.cell;

    WaterFlowTerrain scratch;
    auto& cached = terrain ? *terrain : scratch;
    if (!cached.hasPlanet || cached.planetSeed != planet.seed || cached.planetTime != planet.time
        || !sameAnchor(cached.anchor, anchor) || cached.originX != g.originX || cached.originZ != g.originZ
        || cached.centers.size() != cells || cached.midpoints.size() != 2 * cells) {
        cached.hasPlanet = true;
        cached.planetSeed = planet.seed;
        cached.planetTime = planet.time;
        cached.anchor = anchor;
        cached.originX = g.originX;
        cached.originZ = g.originZ;
        cached.centers.resize(cells);
        cached.midpoints.assign(2 * cells, std::nullopt);
        const auto sampleRows = [&](int zBegin, int zEnd) {
            int32_t rowHint = -1;
            for (int z = zBegin; z < zEnd; ++z) {
                const double wz = g.originZ + (z + 0.5) * g.cell;
                for (int x = 0; x < n; ++x) {
                    const double wx = g.originX + (x + 0.5) * g.cell;
                    cached.centers[size_t(z) * size_t(n) + size_t(x)] = terrainAt(planet, anchor, wx, wz, rowHint, g.cell * 0.65);
                }
            }
        };
        if (pool && pool->threads() > 1) pool->parallelFor(n, sampleRows, 4);
        else sampleRows(0, n);
    }

    g.bedDepth.assign(cells, -60.0f);
    g.waterDepth.assign(cells, 0.0f);
    g.medium.assign(cells, WaterMedium::Any);
    g.waterBody.assign(cells, 0);
    g.openFaces.assign(cells, 0);
    g.slopeX.assign(cells, 0.0f);
    g.slopeZ.assign(cells, 0.0f);
    g.plumeTurbidity.assign(cells, 0.0f);
    g.velX.assign(cells, 0.0f);
    g.velZ.assign(cells, 0.0f);
    g.vorticity.assign(cells, 0.0f);
    g.rapids.assign(cells, 0.0f);
    g.bankFoam.assign(cells, 0.0f);
    g.windFetch.assign(cells, 0.0f);
    g.iceCover.assign(cells, 0.0f);

    const double baseSea = seaLevel + tideHeight;
    const geometry::Vec3 centerDir = localUnitDir(anchor, centerX, centerZ);
    double centerMeanC = refAirTempC;
    double centerMacroElev = refElevM;
    if (planet.grid && planet.climate.temperature.size() == size_t(planet.grid->cells)) {
        const grid::TriangleSample cTri = grid::locateTriangle(*planet.grid, centerDir, -1);
        centerMeanC = grid::sampleField(planet.climate.temperature, cTri) - 273.15;
        if (planet.topography.elevation.size() == size_t(planet.grid->cells)) {
            centerMacroElev = grid::sampleField(planet.topography.elevation, cTri);
            // Ocean cells store SST in planet.temperature at sea level, never at submerged seabed elevation.
            if (hasOcean) centerMacroElev = std::max(centerMacroElev, seaLevel);
        }
    }
    const double sinLat = centerDir.z;
    // Steady linear drag regularizes wind drift as f approaches zero at the equator.
    // Complex mobility is proportional to (1 + i*f/r)/(1 + (f/r)^2).
    const double coriolisDrag = 2.0 * sinLat;
    const double ekmanGain = 0.024 / (1.0 + coriolisDrag * coriolisDrag);
    const double ekmanX = (windX - windZ * coriolisDrag) * ekmanGain;
    const double ekmanZ = (windZ + windX * coriolisDrag) * ekmanGain;

    // Force the semidiurnal approximation with the Moon's local hour angle, not play time.
    const geometry::SurfaceFrame frame = geometry::geographicFrame(centerDir);
    const geometry::Vec3 equator = normalized(geometry::Vec3{centerDir.x, centerDir.y, 0.0});
    const double moonEast = dot(moonDir, frame.first);
    const double moonMeridian = dot(moonDir, equator);
    const double phase = core::exact::hypot(moonEast, moonMeridian) > 1.0
        ? 2.0 * core::exact::atan2(-moonEast, moonMeridian)
        : kTwoPi * std::remainder(calendarSeconds, 44714.0) / 44714.0;
    const double tideAmp = hasOcean ? (0.28 + 0.42 * clamp01(springNeap)) * core::exact::hypot(centerDir.x, centerDir.y) : 0.0;
    const geometry::Vec3 tide = frame.first * (core::exact::cos(phase) * tideAmp)
        - frame.second * (core::exact::sin(phase) * tideAmp * 0.72 * std::clamp(2.0 * sinLat, -1.0, 1.0));
    const double tideUx = dot(tide, anchor.east), tideUz = dot(tide, anchor.south);

    std::vector<double> ground(cells, baseSea - 40.0);
    std::vector<double> surface(cells, 0.0);
    std::vector<double> discharge(cells, 0.0);
    std::vector<WetOwner> owner(cells);

    for (size_t idx = 0; idx < cells; ++idx) {
        const auto& col = cached.centers[idx];
        ground[idx] = col.ground;
        discharge[idx] = std::max(0.0, col.riverDischarge);
        if (hasOcean && col.oceanConnected) g.bedDepth[idx] = float(baseSea - col.ground);
        const Surface wet = wetSurface(col, hasOcean, baseSea);
        owner[idx] = wet.owner;
        g.medium[idx] = wetMedium(wet.owner);
        surface[idx] = wet.height;
        if (wet.owner != WetOwner::Dry) g.waterDepth[idx] = float(wet.height - col.ground);
    }

    connectWetFacesAndBodies(g, planet, anchor, cached, ground, surface, owner, hasOcean, baseSea);
    if (std::find(g.medium.begin(), g.medium.end(), WaterMedium::Fresh) != g.medium.end()) {
        estimateInlandWindFetch(g, windX, windZ);
    }
    solveWaterFlowVelocities(g, {planet, anchor, cached, ground, surface, discharge, owner,
                                 ekmanX, ekmanZ, tideUx, tideUz, refAirTempC, refElevM, centerMeanC, centerMacroElev});
    advectPlumeAndVorticity(g);
    return g;
}

WaterFlowGrid buildWaterFlowGrid(
    const sim::SphereWorld& world,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double seaLevel,
    double tideHeight,
    double springNeap,
    double windX,
    double windZ,
    double calendarSeconds,
    WaterFlowTerrain* terrain,
    core::Workers* pool,
    double refAirTempC,
    double refElevM) {
    return buildWaterFlowGrid(
        world.planet, world.sky.moon, anchor, centerX, centerZ, seaLevel, tideHeight,
        springNeap, windX, windZ, calendarSeconds, terrain, pool, refAirTempC, refElevM);
}

} // namespace derivean::water
