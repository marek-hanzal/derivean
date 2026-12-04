// Cohesive local ocean/river water projection, async WaterFlow/WaveForcing bake, sea-ice, freshwater ice & impact waves (394 lines).
#include "volcanism/fn/VolcanicAsh.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "game/fn/GameWater.hpp"
#include "terrain/fn/Terrain.hpp"

#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Tide.hpp"
#include "game/type/Game.hpp"
#include "weather/constant/Weather.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/fn/Marine.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "water/fn/CoastalWaves.hpp"
#include "water/fn/WaterFlow.hpp"
#include "water/fn/Waves.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean {
namespace {

constexpr double FlowRefreshMeters = 28.0;
constexpr double FlowRefreshSeconds = 1.5;
// Rebuild sooner when the waterline moves by one tenth of a water voxel, or when M2 advances
// by a minute of local tidal time. This bounds the difference between cached depth and current tide.
constexpr double FlowTideTolerance = double(VoxelSize) / 10.0;
constexpr double FlowTideRefreshSeconds = 60.0;

Position marineForcingPoint(const water::WaterFlowGrid& grid, Position eye, bool* foundMarine = nullptr) {
    double nearest = std::numeric_limits<double>::infinity();
    Position point = eye;
    bool found = false;
    for (int z = 0; z < grid.size; ++z) {
        for (int x = 0; x < grid.size; ++x) {
            const size_t i = size_t(z) * size_t(grid.size) + size_t(x);
            if (grid.medium[i] != water::WaterMedium::Marine || grid.waterDepth[i] <= 0.15f) continue;
            const double wx = grid.originX + (double(x) + 0.5) * grid.cell;
            const double wz = grid.originZ + (double(z) + 0.5) * grid.cell;
            const double d = (eye[0] - wx) * (eye[0] - wx) + (eye[2] - wz) * (eye[2] - wz);
            if (d >= nearest) continue;
            nearest = d;
            point = {wx, eye[1], wz};
            found = true;
        }
    }
    if (foundMarine) *foundMarine = found;
    return point;
}

// When standing on a coastal hill/mountain beyond the 512 m WaterFlowGrid, probe outward up to 28 km
// so the visible distant ocean still receives real basin swell and fetch instead of going flat glass.
Position oceanForcingPoint(const planet::Planet& planet, const geometry::TangentAnchor& anchor,
                           const water::WaterFlowGrid& grid, Position eye, double seaSurfaceY,
                           bool* foundOcean = nullptr) {
    bool found = false;
    const Position local = marineForcingPoint(grid, eye, &found);
    if (found) {
        if (foundOcean) *foundOcean = true;
        return local;
    }
    if (planet.ocean.surfaceWater <= 0.0 || seaSurfaceY < -50000.0) {
        if (foundOcean) *foundOcean = false;
        return eye;
    }

    int32_t hint = -1;
    constexpr std::array<double, 5> radii{512.0, 1536.0, 4096.0, 12288.0, 28000.0};
    constexpr std::array<std::array<double, 2>, 8> dirs{{
        {1.0, 0.0}, {0.70710678, 0.70710678}, {0.0, 1.0}, {-0.70710678, 0.70710678},
        {-1.0, 0.0}, {-0.70710678, -0.70710678}, {0.0, -1.0}, {0.70710678, -0.70710678},
    }};
    for (const double r : radii) {
        const double foot = std::min(r * 0.08, 1200.0);
        for (const auto& d : dirs) {
            const double wx = eye[0] + d[0] * r;
            const double wz = eye[2] + d[1] * r;
            const geometry::Vec3 u = geometry::normalized(anchor.up * anchor.radius + anchor.east * wx + anchor.south * wz);
            const auto col = terrain::sampleTerrain(planet::planetTerrainContext(planet), u, &hint, foot);
            if (col.oceanConnected && col.ground < seaSurfaceY - 0.5) {
                // Confirm exact micro-relief (foot = 0.0) so computeWaveForcing::openAt(0, 0, 0) never rejects a skerry.
                const auto fine = terrain::sampleTerrain(planet::planetTerrainContext(planet), u, &hint, 0.0);
                if (fine.oceanConnected && fine.ground < seaSurfaceY - 0.15) {
                    if (foundOcean) *foundOcean = true;
                    return {wx, eye[1], wz};
                }
            }
        }
    }
    if (foundOcean) *foundOcean = false;
    return eye;
}

double sampleMarineSeaIce(const planet::Planet& planet, const geometry::TangentAnchor& anchor,
                          Position pt, double seaLevel) {
    if (planet.ocean.surfaceWater <= 0.0 || seaLevel < -50000.0 || !planet.grid
        || planet.ocean.seaIce.size() != size_t(planet.grid->cells)) {
        return 0.0;
    }
    int32_t hint = -1;
    const geometry::Vec3 dir = geometry::normalized(geometry::localToEcef(anchor, pt[0], seaLevel, pt[2]));
    grid::TriangleSample tri = grid::locateTriangle(*planet.grid, dir, hint);
    if (!ocean::restrictMarineTriangle(planet.ocean, planet.topography.elevation, seaLevel, tri)) return 0.0;
    return std::clamp(grid::sampleField(planet.ocean.seaIce, tri), 0.0, 1.0);
}

} // namespace

void prepareWater(Game& game, Frame& frame, const terrain::TerrainColumn& column) {
    const planet::World& sw = game.nature.sphere;
    const Position eye = game.physics.eye();
    const geometry::Vec3 ecefGround = geometry::localToEcef(game.anchor, eye[0], column.ground, eye[2]);
    const planet::WorldSample sample = planet::sampleWorld(sw, ecefGround, &game.terrainCellHint, &column);
    const geometry::Vec3 windLocal = geometry::ecefVectorToLocal(game.anchor, sample.wind);
    const bool hasOcean = game.nature.sphere.planet.ocean.surfaceWater > 0.0 && sample.seaLevel > -50000.0;
    const double liquidRainMmH = sample.precipitation * 3.6e6 * (1.0 - sample.snowShare);
    // Base optical media are independent of the observer's ground material and
    // altitude. Spatial sediment variation comes from the water grid.
    water::WaterChemistry chem{};
    chem.salinity = sw.planet.ocean.salinity;
    chem.marineBio = sw.planet.state.marineBio;
    water::pruneWaveImpulses(game.waveImpulses, game.clock);
    if (!game.emittedOceanImpacts.empty()) {
        std::erase_if(game.emittedOceanImpacts, [&](uint64_t id) {
            return std::none_of(sw.activeImpacts.begin(), sw.activeImpacts.end(),
                                [id](const impacts::ImpactEvent& ev) { return ev.id == id; });
        });
    }
    // Live ocean-striking asteroid/bolide impactor injects a causal, radially attenuated impact wave packet upon arrival.
    if (hasOcean && column.oceanConnected && !sw.activeImpacts.empty()) {
        constexpr double kImpactWaveSpeedMs = 45.0;
        const geometry::Vec3 uObs = geometry::normalized(ecefGround);
        for (const auto& ev : sw.activeImpacts) {
            if (!ev.overOcean || ev.waterCavityM < 150.0) continue;
            if (game.emittedOceanImpacts.contains(ev.id)) continue;
            const double distM = std::acos(std::clamp(geometry::dot(uObs, ev.unitDir), -1.0, 1.0)) * geometry::PlanetRadius;
            if (distM >= 250000.0) continue;
            const double clampedDist = std::min(distM, 280.0);
            const double arrivalSec = std::max(0.0, (distM - clampedDist) / kImpactWaveSpeedMs);
            const double tau = sw.instant.seconds - ev.startSeconds;
            if (tau >= arrivalSec && tau <= arrivalSec + 90.0) {
                const geometry::Vec3 localHit = geometry::ecefToLocal(game.anchor, ev.unitDir * (geometry::PlanetRadius + sample.seaLevel));
                const double horiz = std::hypot(localHit.x - eye[0], localHit.z - eye[2]);
                const double dirX = horiz > 1.0 ? ((localHit.x - eye[0]) / horiz) : 1.0;
                const double dirZ = horiz > 1.0 ? ((localHit.z - eye[2]) / horiz) : 0.0;
                const Position origin{eye[0] + dirX * clampedDist, sample.seaLevel, eye[2] + dirZ * clampedDist};
                const double spread = distM <= 280.0 ? 1.0 : 280.0 / distM;
                const double effEnergy = ev.waterEnergyJoules * spread * spread;
                pushWaveImpulse(game.waveImpulses, origin, game.clock, effEnergy, water::WaveImpulseKind::Impact);
                game.emittedOceanImpacts.insert(ev.id);
            }
        }
    }
    const double tideMean = hasOcean ? astronomy::wetTideMean(sw.sky, sw.planet.ocean.tideMoments) : 0.0;
    const double seaScale = hasOcean ? 1.0 : 0.0;
    // Evaluate astronomical tide at the sea-surface radius matching `tideMoments.radius` (zero volume bias; DREV-041).
    const geometry::Vec3 ecefSea = hasOcean
        ? geometry::normalized(ecefGround) * (geometry::PlanetRadius + sample.seaLevel)
        : ecefGround;
    const double pressureAnomalyPa = hasOcean && !sw.air.pressure.empty()
        ? water::waterSurfacePressureAnomaly(sample.seaLevelPressure, sw.air.referencePressurePa,
                                           sample.seaLevel - weather::weatherDatum((sw.planet).climate))
        : 0.0;
    const water::TideEstimate tide = water::computeTideEstimate(sw.sky, ecefSea, seaScale, pressureAnomalyPa, tideMean);
    const double calendarTime = sw.instant.seconds;

    // Collect any completed background WaterFlow + WaveForcing bake before deciding if a new refresh is due.
    if (game.waterFlowJobs.finished) {
        auto done = game.waterFlowJobs.finished->collect();
        std::optional<WaterFlowJobResult> latest;
        for (auto& res : done) {
            if (res.ticket == game.waterFlowJobs.tickets) {
                game.waterFlowJobs.inFlight = false;
                if (res.epoch == game.anchorEpoch && !game.groundFlows.waterTerrainDirty)
                    latest = std::move(res);
            }
        }
        if (latest) {
            game.waterFlow = std::move(latest->grid);
            game.waterFlowTerrain = std::move(latest->terrain);
            game.waterFlowOrigin = latest->origin;
            game.waterFlowEpoch = latest->epoch;
            game.waterFlowCalendar = latest->calendar;
            game.waterFlowTide = latest->tide;
            game.waterFlowTempC = latest->tempC;
            if (latest->hasForcing) {
                game.waveForcing = latest->forcing;
                game.waveForcingSeaIce = latest->seaIce;
                game.waveForcingTime = game.clock;
                game.waveForcingTide = latest->tide;
            }
            frame.waterFlow = WaterFlowProjection{++game.waterFlowVersion, game.waterFlow};
        }
    }

    const double airTempC = sample.temperature - 273.15;
    // sample.temperature is evaluated at max(ground, sphereWaterSurface(column)) in SphereQuery.cpp (never at submerged seabed).
    const double refAirElev = std::max(column.ground, terrain::waterSurface(column));
    game.lastFreshwaterIce = sample.freshwaterIce;
    game.lastFreshwaterIceThicknessM = sample.freshwaterIceThicknessM;
    const double moved = std::hypot(eye[0] - game.waterFlowOrigin[0], eye[2] - game.waterFlowOrigin[2]);
    const bool changedAnchor = game.waterFlowEpoch != game.anchorEpoch;
    const bool movedOrigin = moved >= FlowRefreshMeters || changedAnchor;
    const bool tideHeightChanged = hasOcean && std::abs(tide.tideHeight - game.waterFlowTide) > FlowTideTolerance;
    const bool tidePhaseChanged = hasOcean && std::abs(calendarTime - game.waterFlowCalendar) >= FlowTideRefreshSeconds;
    const bool freezeTempChanged = (airTempC < 4.0 || game.waterFlowTempC < 4.0)
        && std::abs(airTempC - game.waterFlowTempC) >= 1.5;
    const bool timeRefresh = game.clock - game.lastFlowTimeSec >= FlowRefreshSeconds;
    const bool terrainDirty = game.groundFlows.waterTerrainDirty;
    const bool flowDue = movedOrigin || timeRefresh || tideHeightChanged || tidePhaseChanged
        || freezeTempChanged || frame.timeJumped || terrainDirty;
    const bool flowSyncDue = game.waterFlowVersion == 0 || changedAnchor || frame.timeJumped;

    if (flowSyncDue) {
        ++game.waterFlowJobs.tickets;
        game.waterFlowJobs.inFlight = false;
        if (changedAnchor || terrainDirty) game.waterFlowTerrain = {};
        game.groundFlows.waterTerrainDirty = false;
        if (movedOrigin) game.waterFlowOrigin = eye;
        core::Workers* fastPool = game.nature.crew ? &*game.nature.crew : nullptr;
        game.waterFlow = water::buildWaterFlowGrid(
            planet::planetTerrainContext(sw.planet), sw.sky.moon, game.anchor, game.waterFlowOrigin[0], game.waterFlowOrigin[2], sample.seaLevel,
            tide.tideHeight, tide.springNeap, windLocal.x, windLocal.z, calendarTime, &game.waterFlowTerrain,
            fastPool, airTempC, refAirElev);
        game.waterFlowEpoch = game.anchorEpoch;
        game.waterFlowCalendar = calendarTime;
        game.waterFlowTide = tide.tideHeight;
        game.waterFlowTempC = airTempC;
        game.lastFlowTimeSec = game.clock;
        frame.waterFlow = WaterFlowProjection{++game.waterFlowVersion, game.waterFlow};

        // The local field can be viewed from dry shore or coastal ridges. Trace wind fetch & swell
        // from the nearest mapped or visible marine cell while keeping wave reference depth-independent.
        bool foundOcean = column.oceanConnected && column.ground < sample.seaLevel + tide.tideHeight - 0.15;
        const Position point = foundOcean
            ? eye : oceanForcingPoint(sw.planet, game.anchor, game.waterFlow, eye, sample.seaLevel + tide.tideHeight, &foundOcean);
        game.waveForcing = water::computeWaveForcing(planet::planetTerrainContext(sw.planet), game.anchor, point[0], point[2], windLocal.x, windLocal.z,
            sample.seaLevel, tide.tideHeight);
        game.waveForcingSeaIce = foundOcean ? sampleMarineSeaIce(sw.planet, game.anchor, point, sample.seaLevel) : 0.0;
        game.waveForcingTime = game.clock;
        game.waveForcingTide = tide.tideHeight;
    } else if (flowDue && !game.waterFlowJobs.inFlight) {
        if (terrainDirty) game.waterFlowTerrain = {};
        game.groundFlows.waterTerrainDirty = false;
        const Position nextOrigin = movedOrigin ? eye : game.waterFlowOrigin;
        game.lastFlowTimeSec = game.clock;
        if (auto* pool = game.nature.bgCrew(); pool && game.nature.planetSnapshot && game.waterFlowJobs.finished) {
            const uint64_t ticket = ++game.waterFlowJobs.tickets;
            const uint64_t epoch = game.anchorEpoch;
            const geometry::TangentAnchor anchor = game.anchor;
            const geometry::Vec3 moonDir = sw.sky.moon;
            const double seaLvl = sample.seaLevel;
            const double tideH = tide.tideHeight;
            const double springNeap = tide.springNeap;
            const double wx = windLocal.x, wz = windLocal.z;
            const double refElev = refAirElev;
            const bool eyeIsMarine = column.oceanConnected && column.ground < seaLvl + tideH - 0.15;
            auto planetSnap = game.nature.planetSnapshot;
            auto mailbox = game.waterFlowJobs.finished;
            // Move cached terrain samples into the background job (zero copy); returned on completion.
            auto terrainCache = std::make_shared<water::WaterFlowTerrain>(std::move(game.waterFlowTerrain));
            game.waterFlowJobs.inFlight = true;
            pool->submit([ticket, epoch, nextOrigin, eye, anchor, moonDir, seaLvl, tideH, springNeap,
                          wx, wz, calendarTime, airTempC, refElev, eyeIsMarine, planetSnap = std::move(planetSnap),
                          terrainCache = std::move(terrainCache), mailbox = std::move(mailbox)]() mutable {
                water::WaterFlowGrid grid = water::buildWaterFlowGrid(
                    planet::planetTerrainContext(*planetSnap), moonDir, anchor, nextOrigin[0], nextOrigin[2], seaLvl,
                    tideH, springNeap, wx, wz, calendarTime, terrainCache.get(), nullptr, airTempC, refElev);
                bool foundOcean = eyeIsMarine;
                const Position point = eyeIsMarine
                    ? eye : oceanForcingPoint(*planetSnap, anchor, grid, eye, seaLvl + tideH, &foundOcean);
                water::WaveForcing forcing = water::computeWaveForcing(
                    planet::planetTerrainContext(*planetSnap), anchor, point[0], point[2], wx, wz, seaLvl, tideH);
                const double seaIce = foundOcean ? sampleMarineSeaIce(*planetSnap, anchor, point, seaLvl) : 0.0;
                mailbox->post(WaterFlowJobResult{
                    ticket, epoch, nextOrigin, calendarTime, tideH, airTempC,
                    std::move(grid), std::move(*terrainCache), forcing, seaIce, true,
                });
            }, -4);
        } else {
            if (movedOrigin) game.waterFlowOrigin = eye;
            game.waterFlow = water::buildWaterFlowGrid(
                planet::planetTerrainContext(sw.planet), sw.sky.moon, game.anchor, game.waterFlowOrigin[0], game.waterFlowOrigin[2], sample.seaLevel,
                tide.tideHeight, tide.springNeap, windLocal.x, windLocal.z, calendarTime, &game.waterFlowTerrain,
                nullptr, airTempC, refAirElev);
            game.waterFlowEpoch = game.anchorEpoch;
            game.waterFlowCalendar = calendarTime;
            game.waterFlowTide = tide.tideHeight;
            game.waterFlowTempC = airTempC;
            frame.waterFlow = WaterFlowProjection{++game.waterFlowVersion, game.waterFlow};

            bool foundOcean = column.oceanConnected && column.ground < sample.seaLevel + tide.tideHeight - 0.15;
            const Position point = foundOcean
                ? eye : oceanForcingPoint(sw.planet, game.anchor, game.waterFlow, eye, sample.seaLevel + tide.tideHeight, &foundOcean);
            game.waveForcing = water::computeWaveForcing(planet::planetTerrainContext(sw.planet), game.anchor, point[0], point[2], windLocal.x, windLocal.z,
                sample.seaLevel, tide.tideHeight);
            game.waveForcingSeaIce = foundOcean ? sampleMarineSeaIce(sw.planet, game.anchor, point, sample.seaLevel) : 0.0;
            game.waveForcingTime = game.clock;
            game.waveForcingTide = tide.tideHeight;
        }
    }

    auto next = water::computeWaveField(sw.sky, ecefSea, sample.seaLevel, windLocal.x, windLocal.z, game.clock,
        seaScale, pressureAnomalyPa, liquidRainMmH, chem, tideMean, game.waveForcing);
    // Pack ice damps wind-sea and ocean swell (Squire et al. 1995) while floating freely on astronomical tides.
    // Reuses the cached marine-point sea ice refreshed alongside waveForcing (zero per-frame terrain probes).
    const double waveSeaIce = std::max(column.oceanConnected ? sample.seaIce : 0.0, game.waveForcingSeaIce);
    if (waveSeaIce > 1e-4) {
        const double iceAtten = 1.0 - 0.85 * std::clamp(waveSeaIce, 0.0, 1.0);
        for (auto& band : next.components) band.amplitude *= iceAtten;
        next.significantHeight *= iceAtten;
        next.waveEnergy *= iceAtten * iceAtten;
    }
    if (game.waveAnchor && geometry::dot(game.waveAnchor->up, game.anchor.up) > 0.99985) {
        const geometry::Vec3 prev = geometry::ecefToLocal(*game.waveAnchor, ecefGround);
        water::rebaseWaveField(next, game.waves, prev.x, prev.z, eye[0], eye[2]);
    }
    game.waveAnchor = game.anchor;
    next.impulses = game.waveImpulses;
    next.vortices = game.waterFlow.vortices;
    game.waves = std::move(next);
    if (!game.waterEnv.active) {
        game.waterEnv.active = true;
        game.waterEnv.evaporationAt = [&game](Cell point) {
            const auto& world = game.nature.sphere;
            const Position local = cellCenter(point);
            const geometry::Vec3 ecef = geometry::localToEcef(game.anchor, local[0], local[1], local[2]);
            const double radius = geometry::length(ecef);
            const geometry::Vec3 up = ecef * (1.0 / radius);
            const auto air = volcanism::sampleVolcanicSpectralAir(world.air, up, radius - geometry::PlanetRadius - weather::weatherDatum((world.planet).climate),
                                                      world.activeEvents, world.instant.seconds);
            // Approximate surface shortwave from top-of-atmosphere insolation and local cloud cover.
            const double solar = astronomy::insolation(world.sky, up) * 0.70 * (1.0 - 0.65 * air.cloudCover)
                               * game.waterEnv.shortwaveTransmission;
            return openWaterEvaporation(air.temperature - 273.15, air.humidity, geometry::length(air.wind), solar, air.pressure);
        };
    }
    // Active voxel water spans a few metres. It shares the exact ash-shadow sample already
    // taken at the player's footing, avoiding a plume ray for each wet tile.
    const double clearSolar = astronomy::insolation(sw.sky, sample.unitDir);
    game.waterEnv.shortwaveTransmission = clearSolar > 0.0
        ? std::clamp(sample.solarIrradiance / clearSolar, 0.0, 1.0) : 1.0;
    game.waterEnv.rainRateMs = std::max(0.0, sample.precipitation * (1.0 - sample.snowShare));
    game.waterEnv.rainCenter = cellAt(eye);
    game.waterEnv.rainRadiusVoxels = 64;
    game.waterEnv.rainSeaLevel = (hasOcean && column.oceanConnected) ? (sample.seaLevel + game.waves.tideHeight) : -1e9;
}

void projectWaterState(const Game& game, Frame& frame) {
    const water::WaterOptics fresh = water::computeWaterOptics({
        .salinity = 0.0,
        .sedimentTurbidity = 0.06,
    }, 0.0);
    frame.waves = {
        game.waves.tideHeight,
        game.waves.barometricSurge,
        game.waves.rainIntensity,
        game.waves.springNeap,
        game.waves.windSpeed,
        game.waves.waveEnergy,
        game.waves.significantHeight,
        game.waves.fetchMeters,
        game.waves.dominantPeriod,
        game.waves.time,
        game.waves.seaLevel,
        game.waves.absorption,
        game.waves.scatter,
        game.waves.components,
        game.waves.impulses,
        game.waves.vortices,
        fresh.absorption,
        fresh.scatter,
        {},
        game.lastFreshwaterIce,
        game.lastFreshwaterIceThicknessM,
    };
    // Project the world signal around the camera for drawing only. The calendar,
    // propagation and all gameplay queries stay in World.
    const auto& world = game.nature.sphere;
    const Position eye = game.physics.eye();
    const auto& anchor = game.anchor;
    const auto dir = geometry::normalized(geometry::localToEcef(anchor, eye[0], 0.0, eye[2]));
    for (const auto& signal : tsunami::tsunamiSignals(world.tsunamis, world.planet.grid.get(), world.planet.ocean,
                                                      world.planet.topography.elevation, dir, world.instant.seconds, 4000.0)) {
        const auto slowness = geometry::ecefVectorToLocal(anchor, signal.slowness);
        frame.waves.tsunamis.push_back({signal.age, signal.period, signal.amplitude, signal.depth,
                                       slowness.x, slowness.z});
    }
    std::stable_sort(frame.waves.tsunamis.begin(), frame.waves.tsunamis.end(),
                     [](const auto& a, const auto& b) { return a.amplitude > b.amplitude; });
}

} // namespace derivean
