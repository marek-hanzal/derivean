// Cohesive per-frame planetary sky, weather, celestial, severe-storm, geodynamics & acoustic geometry projection (~728 lines):
// Bridges authoritative S² atmosphere, clouds, global weather atlas, J2000 night sky, coastal wave spectrum,
// dust-storm saltation, convective lightning rate, supercell tornado telemetry, and local acoustics into Frame.
#include "game/type/WorldProjection.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "planet/type/WorldSample.hpp"
#include "terrain/fn/Terrain.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/NightSky.hpp"
#include "astronomy/fn/Place.hpp"
#include "game/fn/SphereClouds.hpp"
#include "game/type/GameVolcano.hpp"
#include "weather/constant/Weather.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "weather/fn/StormSystems.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>

namespace derivean {
namespace {

Position toPos(geometry::Vec3 v) { return {v.x, v.y, v.z}; }

// Samples cached mesoscale cloud/rain/snow at the player's current ENU feet every frame (DREV-050).
void sampleMesoCloudsAt(Game& game, Position feet) {
    if (!game.latestClouds) return;
    const auto& proj = *game.latestClouds;
    const auto& cf = proj.field;
    if (cf.size <= 0 || cf.cell <= 0.0f) return;
    const int cx = std::clamp(int(std::floor((feet[0] - proj.origin[0]) / cf.cell)), 0, cf.size - 1);
    const int cz = std::clamp(int(std::floor((feet[2] - proj.origin[1]) / cf.cell)), 0, cf.size - 1);
    const size_t cidx = size_t(cz) * size_t(cf.size) + size_t(cx);
    const double clear = (1.0 - double(cf.band[0].cover[cidx]))
                       * (1.0 - double(cf.band[1].cover[cidx]))
                       * (1.0 - double(cf.band[2].cover[cidx]));
    game.mesoCloudCover = std::clamp(1.0 - clear, 0.0, 1.0);
    game.mesoValid = true;
}

bool cloudsOutsideGrid(const Game& game, Position feet) {
    if (!game.latestClouds) return true;
    const auto& proj = *game.latestClouds;
    const auto& cf = proj.field;
    if (cf.size <= 0 || cf.cell <= 0.0f) return true;
    const double fx = (feet[0] - proj.origin[0]) / double(cf.cell);
    const double fz = (feet[2] - proj.origin[1]) / double(cf.cell);
    return fx < 1.5 || fz < 1.5 || fx > double(cf.size) - 1.5 || fz > double(cf.size) - 1.5;
}

void applyCloudProjection(Game& game, Frame& frame, CloudProjection proj, Position feet, double calendarSec, double airTime) {
    game.latestClouds = proj;
    sampleMesoCloudsAt(game, feet);
    game.cloudsCalendar = calendarSec;
    game.cloudsAirTime = airTime;
    game.cloudsEpoch = game.anchorEpoch;
    frame.clouds = std::move(proj);
}

} // namespace

void prepareClouds(Game& game, Frame& frame, bool recentered) {
    // Collect any completed off-thread 32x32 cloud projection before deciding whether a new one is due.
    if (game.cloudJobs.finished) {
        auto done = game.cloudJobs.finished->collect();
        std::optional<CloudJobResult> latest;
        for (auto& res : done) {
            if (res.ticket == game.cloudJobs.tickets) {
                game.cloudJobs.inFlight = false;
                if (res.epoch == game.anchorEpoch) latest = std::move(res);
            }
        }
        if (latest) {
            // Sample completed cloud field at the player's current feet rather than dispatch-time feet (DREV-050).
            applyCloudProjection(game, frame, std::move(latest->projection), game.physics.feet(), latest->calendar, latest->airTime);
        }
    }

    // Boot, recenter/teleport, moving near the cached cloud-grid boundary, or explicit discrete calendar jump runs
    // synchronously so the skipped frame has immediate clouds; continuous background refreshes run on E-cores at
    // 1.5 s (1x) or 0.45 s during timelapse / right after a T42 weather step so transitions stay fluid (DREV-021/050).
    const Position feetNow = game.physics.feet();
    const bool cloudsSyncDue = !game.mesoValid
        || recentered
        || game.cloudsEpoch != game.anchorEpoch
        || frame.timeJumped
        || cloudsOutsideGrid(game, feetNow);
    const double simElapsedSinceClouds = std::abs(game.calendar.seconds - game.cloudsCalendar);
    const bool airSteppedSinceClouds = game.nature.sphere.air.timeSeconds != game.cloudsAirTime;
    const double cloudRefreshInterval = (airSteppedSinceClouds || simElapsedSinceClouds >= 30.0) ? 0.45 : 1.5;
    const bool cloudsAsyncDue = !cloudsSyncDue && (game.clock - game.cloudsClock) >= cloudRefreshInterval;
    if (cloudsSyncDue) {
        ++game.cloudJobs.tickets;
        game.cloudJobs.inFlight = false;
        game.cloudsClock = game.clock;
        core::Workers* fastPool = game.nature.crew ? &*game.nature.crew : nullptr;
        applyCloudProjection(
            game, frame,
            projectSphereClouds(game.nature.sphere, game.anchor, feetNow[0], feetNow[2], game.calendar.seconds, fastPool),
            feetNow, game.calendar.seconds, game.nature.sphere.air.timeSeconds);
    } else if (cloudsAsyncDue && !game.cloudJobs.inFlight) {
        game.cloudsClock = game.clock;
        if (auto* pool = game.nature.bgCrew(); pool && game.nature.planetSnapshot && game.nature.airSnapshot && game.cloudJobs.finished) {
            const uint64_t ticket = ++game.cloudJobs.tickets;
            const uint64_t epoch = game.anchorEpoch;
            const double calSec = game.calendar.seconds;
            const geometry::TangentAnchor anchor = game.anchor;
            auto planetSnap = game.nature.planetSnapshot;
            // Zero-copy immutable air snapshot (avoids copying 2.1 MB SpectralAir + Legendre tables on SimThread).
            auto airSnap = game.nature.airSnapshot;
            auto events = game.nature.sphere.activeEvents;
            volcanism::VolcanicFlowState ashSnap{.ashDebits = game.nature.sphere.volcanicFlows.ashDebits};
            const double airTime = airSnap->timeSeconds;
            auto mailbox = game.cloudJobs.finished;
            game.cloudJobs.inFlight = true;
            pool->submit([ticket, epoch, calSec, airTime, anchor, feetNow, planetSnap = std::move(planetSnap),
                          airSnap = std::move(airSnap), events = std::move(events), ashSnap = std::move(ashSnap),
                          mailbox = std::move(mailbox)]() mutable {
                mailbox->post(CloudJobResult{
                    ticket, epoch, calSec, airTime,
                    projectSphereClouds(*planetSnap, *airSnap, anchor, feetNow[0], feetNow[2], calSec, nullptr, events, &ashSnap),
                });
            }, 0);
            if (game.cloudsEpoch == game.anchorEpoch) sampleMesoCloudsAt(game, feetNow);
        } else {
            ++game.cloudJobs.tickets;
            core::Workers* fastPool = game.nature.crew ? &*game.nature.crew : nullptr;
            applyCloudProjection(
                game, frame,
                projectSphereClouds(game.nature.sphere, game.anchor, feetNow[0], feetNow[2], game.calendar.seconds, fastPool),
                feetNow, game.calendar.seconds, game.nature.sphere.air.timeSeconds);
        }
    } else if (game.cloudsEpoch == game.anchorEpoch) {
        // Re-sample the cached cloud grid at the player's live feet every frame so crossing a 12 km cell updates immediately (DREV-050).
        sampleMesoCloudsAt(game, feetNow);
    }
}

GlobalWeatherMap packGlobalWeatherSnapshot(const weather::SpectralAir& air) {
    static std::atomic<uint64_t> nextWeatherRevision{1};
    const auto [cold, hot] = std::minmax_element(air.temperature.begin(), air.temperature.end());
    const float temperatureScale = cold == air.temperature.end() ? 1.0f
        : float(std::max(1.0, std::max(std::abs(*cold - 273.15), std::abs(*hot - 273.15)) / 45.0));
    GlobalWeatherMap gw{
        weather::GlobalWeatherWidth,
        weather::GlobalWeatherHeight,
        weather::packGlobalWeatherMap(air, temperatureScale),
        {},
        float(air.referencePressurePa / weather::StandardPressurePa),
        temperatureScale,
        nextWeatherRevision.fetch_add(1, std::memory_order_relaxed),
    };
    gw.storms.reserve(air.storms.size());
    for (const auto& sc : air.storms) {
        if (sc.intensity < 0.18) continue;
        const int kind = sc.kind == weather::StormKind::Hurricane ? 1
                       : sc.kind == weather::StormKind::Extratropical ? 2 : 3;
        gw.storms.push_back({
            kind,
            {sc.center.x, sc.center.y, sc.center.z},
            sc.intensity,
            sc.radiusMax * 0.001,
            sc.radiusOuter * 0.001,
            sc.maxWind,
        });
    }
    return gw;
}

void projectSky(Game& game, Frame& frame, std::optional<double> standing, bool recentered,
                const terrain::TerrainColumn* groundColumn, bool teleported) {
    const chronology::Calendar& calendar = game.calendar;
    frame.calendar = calendar;
    frame.dayOfYear = chronology::dayOfYear(calendar);
    frame.hour = chronology::hourOfDay(calendar);
    const planet::World& sw = game.nature.sphere;
    frame.calendarEpoch = sw.instant.epoch;
    frame.utcHour = astronomy::meanSolarTime(sw.sky, {1.0, 0.0, 0.0});
    frame.equationOfTime = astronomy::equationOfTime(sw.sky);
    frame.solarDay = astronomy::solarDay(sw.sky.deep.siderealDay);

    const planet::PlanetSummary pSum = planet::planetMeta(sw.planet);
    const double groundY = standing.value_or(frame.eye[1] - PlayerEyeHeight);
    const geometry::Vec3 ecefEye = geometry::localToEcef(game.anchor, frame.eye[0], frame.eye[1], frame.eye[2]);
    const geometry::Vec3 ecefGround = geometry::localToEcef(game.anchor, frame.eye[0], groundY, frame.eye[2]);
    const planet::WorldSample sample = planet::sampleWorld(game.nature.sphere, ecefGround, game.terrainHint, groundColumn);
    const double eyeAlt = geometry::length(ecefEye) - geometry::PlanetRadius;
    const geometry::Vec3 uEye = geometry::normalized(ecefEye);
    const auto atEye = game.flying
        ? std::optional{planet::sampleWorldVolcanicAir(sw, uEye, eyeAlt, sw.instant.seconds)}
        : std::nullopt;
    const double localTemperature = atEye ? atEye->temperature : sample.temperature;
    const double localPressure = atEye ? atEye->pressure : sample.pressure;
    const double localHumidity = atEye ? atEye->humidity : sample.humidity;
    const double localDust = atEye ? atEye->dust : sample.dust;

    // Topocentric directions from ecefEye match nightSkyAt() / sunCoverage() eclipse geometry exactly (DREV-030).
    const geometry::Vec3 eyeSunDir = geometry::normalized(sw.sky.sun - ecefEye);
    const geometry::Vec3 eyeMoonDir = astronomy::moonDirection(sw.sky, ecefEye);
    const geometry::Vec3 sunLocal = geometry::ecefVectorToLocal(game.anchor, eyeSunDir);
    const geometry::Vec3 moonLocal = geometry::ecefVectorToLocal(game.anchor, eyeMoonDir);
    const geometry::Vec3 windLocal = geometry::ecefVectorToLocal(game.anchor, atEye ? atEye->wind : sample.wind);

    frame.sun = toPos(sunLocal);
    frame.moon = toPos(moonLocal);

    // Repack and transmit the 65 KB global weather atlas when T42 stepped, throttled to <= 4 Hz during fast timelapse (DREV-022).
    // Prefer the pre-packed atlas produced off-thread by the background T42 weather worker when available.
    const double airTime = game.nature.sphere.air.timeSeconds;
    const bool weatherMapDue = airTime != game.weatherMapAirTime
        && (game.weatherMapClock < -1e8 || frame.timeJumped || (game.clock - game.weatherMapClock) >= 0.25);
    if (weatherMapDue) {
        if (game.pendingGlobalWeather && game.pendingGlobalWeatherAirTime == airTime) {
            frame.globalWeather = std::move(*game.pendingGlobalWeather);
            game.pendingGlobalWeather.reset();
        } else {
            frame.globalWeather = packGlobalWeatherSnapshot(game.nature.sphere.air);
        }
        game.weatherMapAirTime = airTime;
        game.weatherMapClock = game.clock;
    }

    const double localRainMmH = sample.precipitation * 3.6e6 * (1.0 - sample.snowShare);
    const double localSnowMmH = sample.precipitation * 3.6e6 * sample.snowShare;
    const double localCover = game.mesoValid ? game.mesoCloudCover : sample.cloudCover;
    const double tempC = localTemperature - 273.15;
    const double snowPack = std::clamp(sample.snowpack, 0.0, 160.0);
    const double rawLag = std::max(0.0, game.calendar.seconds - sw.air.timeSeconds);
    const double weatherLag = rawLag >= 900.0 ? rawLag : 0.0;
    frame.weather = {
        tempC,
        localRainMmH,
        localSnowMmH,
        windLocal.x,
        windLocal.z,
        localCover,
        localHumidity,
        localPressure,
        snowPack,
        weatherLag,
    };

    frame.sphere = {
        geometry::PlanetRadius,
        sample.seaLevel,
        toPos(ecefEye),
        sample.latitude,
        sample.longitude,
        eyeAlt,
        toPos(game.anchor.up),
        toPos(game.anchor.east),
        toPos(game.anchor.south),
        sample.digFloor,
        localDust,
        sample.solarIrradiance,
        recentered,
    };

    // Authoritative S2 night-sky projection (J2000 vault, planets, comets, IMO meteor showers, Moon eclipses, OVATION aurora).
    const astronomy::NightSkyState ns = astronomy::nightSkyAt(
        game.nature.sphere.instant, game.nature.sphere.sky, ecefEye, geometry::PlanetRadius, pSum.seed,
        pSum.magneticFieldMicroT, pSum.magneticPolarity, pSum.reversalFactor);
    CelestialFrame& c = frame.celestial;
    c.j2000X = toPos(geometry::ecefVectorToLocal(game.anchor, ns.j2000X));
    c.j2000Y = toPos(geometry::ecefVectorToLocal(game.anchor, ns.j2000Y));
    c.j2000Z = toPos(geometry::ecefVectorToLocal(game.anchor, ns.j2000Z));
    c.j2000EcefX = toPos(ns.j2000X);
    c.j2000EcefY = toPos(ns.j2000Y);
    c.j2000EcefZ = toPos(ns.j2000Z);
    c.earthApex = toPos(geometry::ecefVectorToLocal(game.anchor, ns.earthApex));
    c.moonSunward = toPos(geometry::ecefVectorToLocal(game.anchor, ns.moonSunward));
    c.moonIllumination = ns.moonIllumination;
    c.moonAngularRadius = ns.moonAngularRadius;
    c.lunarEclipsePenumbra = ns.lunarEclipsePenumbra;
    c.lunarEclipseUmbra = ns.lunarEclipseUmbra;
    c.solarEclipseCoverage = ns.solarEclipseCoverage;

    for (size_t i = 0; i < ns.planets.size(); ++i) {
        const auto& p = ns.planets[i];
        c.planets[i] = {p.id, toPos(geometry::ecefVectorToLocal(game.anchor, p.dir)), toPos(p.dir), p.magnitude, p.bv};
    }
    c.comets.clear();
    c.comets.reserve(ns.comets.size());
    for (const auto& cm : ns.comets) {
        c.comets.push_back({
            cm.id,
            toPos(geometry::ecefVectorToLocal(game.anchor, cm.dir)),
            toPos(geometry::ecefVectorToLocal(game.anchor, cm.ionTailDir)),
            toPos(geometry::ecefVectorToLocal(game.anchor, cm.dustTailDir)),
            cm.magnitude,
            cm.tailRad,
        });
    }
    c.showers.clear();
    c.showers.reserve(ns.showers.size());
    for (const auto& sh : ns.showers) {
        c.showers.push_back({
            sh.id,
            toPos(geometry::ecefVectorToLocal(game.anchor, sh.radiantDir)),
            sh.zhr,
            sh.speedKmS,
            sh.popIndex,
        });
    }
    c.aurora = {
        toPos(ns.aurora.dipoleNorthEcef),
        ns.aurora.kp,
        ns.aurora.ovalLatRad,
        ns.aurora.ovalWidthRad,
        ns.aurora.intensity,
        ns.aurora.electronEnergyKeV,
        ns.aurora.oxygenShare,
        ns.aurora.nitrogenShare,
        ns.aurora.localIntensity,
    };

    const bool hasOcean = pSum.hasOcean && sample.seaLevel > -50000.0;
    const Material bedMat = sample.surface;
    // Continuous local acoustic geometry (cached per 1.5 m step or recenter):
    // 1. Horizontal distance & ENU direction to nearest ocean shoreline (smooth beach/cliff surf transitions).
    // 2. Canyon/valley wall enclosure angle (0 = flat open plain, 1 = steep rocky canyon/gorge).
    // 3. Voxel overhead shelter (0 = open sky, 1 = rock overhang or cave roof).
    const double moved3 = std::sqrt(
        (frame.eye[0] - game.acousticsProbePos[0]) * (frame.eye[0] - game.acousticsProbePos[0]) +
        (frame.eye[1] - game.acousticsProbePos[1]) * (frame.eye[1] - game.acousticsProbePos[1]) +
        (frame.eye[2] - game.acousticsProbePos[2]) * (frame.eye[2] - game.acousticsProbePos[2]));
    const bool probeDue = (game.acousticsProbeEpoch != game.anchorEpoch)
        || (moved3 >= 1.5 && ((game.clock - game.acousticsProbeClock) >= 0.15 || moved3 >= 8.0));
    if (probeDue) {
        game.acousticsProbePos = frame.eye;
        game.acousticsProbeEpoch = game.anchorEpoch;
        game.acousticsProbeClock = game.clock;
        AcousticEnvironment env{};

        planet::QueryHint probeHint = game.terrainHint;
        const auto sampleColAt = [&](double dx, double dz) {
            const geometry::Vec3 pEcef = geometry::localToEcef(game.anchor, frame.eye[0] + dx, frame.eye[1], frame.eye[2] + dz);
            return planet::samplePlanetTerrain(game.nature.sphere, geometry::normalized(pEcef), &probeHint);
        };
        const auto isOceanCol = [&](const terrain::TerrainColumn& col) {
            return hasOcean && col.oceanConnected && col.ground < col.seaLevel + game.waves.tideHeight + 0.15;
        };

        // Skip 32-call macro cliff scan during high-altitude flight (> 220 m AGL) where valley wall reflections vanish.
        const bool scanMacroWalls = !groundColumn || (eyeAlt - groundColumn->ground) < 220.0;
        constexpr double kTopoRings[4] = {14.0, 36.0, 85.0, 175.0};
        double sumElevRad = 0.0;
        double invWallSum = 0.0;
        int wallHits = 0;
        for (int k = 0; k < 8; ++k) {
            const double a = k * 0.7853981633974483;
            const double cx = std::cos(a), sz = std::sin(a);
            double maxAngle = 0.0;
            double nearestWall = 220.0;

            // 1. Voxel wall ray up to 24 m (detects caves, dug pits, narrow slots, built stone walls).
            for (int step = 2; step <= 24; step += 2) {
                const double dist = double(step);
                const Cell c1 = cellAt({frame.eye[0] + cx * dist, frame.eye[1] + 0.4, frame.eye[2] + sz * dist});
                const Cell c2 = cellAt({frame.eye[0] + cx * dist, frame.eye[1] + 2.2, frame.eye[2] + sz * dist});
                const bool hit1 = known(game.world, chunkOf(c1)) && materialAt(game.world, c1) != Material::Air
                    && materialInfo(materialAt(game.world, c1)).matter != Matter::Liquid;
                const bool hit2 = known(game.world, chunkOf(c2)) && materialAt(game.world, c2) != Material::Air
                    && materialInfo(materialAt(game.world, c2)).matter != Matter::Liquid;
                if (hit1 && hit2) {
                    nearestWall = dist;
                    break;
                }
            }

            // 2. Macro terrain horizon angles & steep cliff wall distance (only walls steeper than ~23 deg).
            if (scanMacroWalls) {
                for (double r : kTopoRings) {
                    const auto col = sampleColAt(cx * r, sz * r);
                    const double dh = col.ground - eyeAlt;
                    if (dh > 0.0) {
                        maxAngle = std::max(maxAngle, std::atan2(dh, r));
                        if (dh > r * 0.42 && r < nearestWall) {
                            nearestWall = r;
                        }
                    }
                }
            }
            sumElevRad += maxAngle;
            if (nearestWall < 219.0) {
                invWallSum += 1.0 / std::max(2.5, nearestWall);
                ++wallHits;
            }
        }
        const double avgDeg = (sumElevRad / 8.0) * (180.0 / 3.14159265358979323846);
        env.canyonEnclosure = std::clamp((avgDeg - 4.0) / 34.0, 0.0, 1.0);
        // Harmonic mean wall distance weighted across all 8 directions (open directions pull mean outward).
        const double meanInvDist = (invWallSum + double(8 - wallHits) / 220.0) / 8.0;
        env.wallDistance = std::clamp(1.0 / std::max(meanInvDist, 1.0 / 220.0), 2.5, 220.0);

        // Continuous ocean shoreline distance, coherent direction vector, and Maekawa barrier excess delta.
        // Skipped during high-altitude flight (> 340 m above sea level) where coastal surf is inaudible.
        if (hasOcean && (eyeAlt - sample.seaLevel) < 340.0) {
            const bool hereOcean = groundColumn
                ? isOceanCol(*groundColumn)
                : isOceanCol(sampleColAt(0.0, 0.0));
            if (hereOcean) {
                env.oceanDistance = 0.0;
            } else {
                constexpr double kOceanRings[7] = {3.0, 8.0, 18.0, 38.0, 80.0, 165.0, 320.0};
                double prevR = 0.0;
                for (double r : kOceanRings) {
                    double sumX = 0.0, sumZ = 0.0;
                    double anyHitX = 1.0, anyHitZ = 0.0;
                    int hits = 0;
                    for (int k = 0; k < 8; ++k) {
                        const double a = k * 0.7853981633974483;
                        const double cx = std::cos(a), sz = std::sin(a);
                        if (isOceanCol(sampleColAt(cx * r, sz * r))) {
                            sumX += cx;
                            sumZ += sz;
                            anyHitX = cx;
                            anyHitZ = sz;
                            ++hits;
                        }
                    }
                    if (hits > 0) {
                        // Mean direction preserves directional coherence (|dir| -> 0 on a small surrounded island).
                        const double meanX = sumX / double(hits);
                        const double meanZ = sumZ / double(hits);
                        const double meanLen = std::hypot(meanX, meanZ);
                        // Bisect along mean direction when coherent, else along an actual hitting ray.
                        const double bx = meanLen > 0.25 ? (meanX / meanLen) : anyHitX;
                        const double bz = meanLen > 0.25 ? (meanZ / meanLen) : anyHitZ;
                        double lo = prevR, hi = r;
                        for (int b = 0; b < 4; ++b) {
                            const double mid = 0.5 * (lo + hi);
                            if (isOceanCol(sampleColAt(bx * mid, bz * mid))) hi = mid;
                            else lo = mid;
                        }
                        env.oceanDistance = 0.5 * (lo + hi);
                        env.oceanDirX = meanX;
                        env.oceanDirZ = meanZ;

                        // Maekawa (1968) barrier diffraction path excess delta (m) over intervening ridges/cliffs
                        // along the line of sight from listener eye to the ocean shoreline.
                        if (env.oceanDistance > 4.0) {
                            const double shoreH = sample.seaLevel + game.waves.tideHeight;
                            const double dDirect = std::hypot(env.oceanDistance, eyeAlt - shoreH);
                            double maxDelta = 0.0;
                            constexpr double kFracs[3] = {0.25, 0.50, 0.75};
                            for (double f : kFracs) {
                                const double distM = env.oceanDistance * f;
                                const auto midCol = sampleColAt(bx * distM, bz * distM);
                                const double lineY = eyeAlt + (shoreH - eyeAlt) * f;
                                if (midCol.ground > lineY + 0.5) {
                                    const double d1 = std::hypot(distM, midCol.ground - eyeAlt);
                                    const double d2 = std::hypot(env.oceanDistance - distM, midCol.ground - shoreH);
                                    maxDelta = std::max(maxDelta, (d1 + d2) - dDirect);
                                }
                            }
                            env.oceanBarrierDelta = maxDelta;
                        }
                        break;
                    }
                    prevR = r;
                }
            }
        }

        // Delany & Bazley (1970) base mineral surface absorption (live snowpack is combined dynamically in @audio
        // so snow accumulation or melt updates reflections even while standing still).
        double baseAbs = 0.06;
        if (bedMat == Material::Snow) baseAbs = 0.78;
        else if (bedMat == Material::Sand || bedMat == Material::Silt || bedMat == Material::Soil
                 || bedMat == Material::Regolith || bedMat == Material::Gravel) baseAbs = 0.34;
        else if (bedMat == Material::Clay || bedMat == Material::Till) baseAbs = 0.24;
        else if (bedMat == Material::Ice) baseAbs = 0.04;
        env.groundAbsorption = baseAbs;
        game.cachedAcoustics = env;
        game.terrainHint = probeHint;
    }

    // Overhead voxel shelter refreshed every frame (5 short cached-chunk checks): guards `known(world, chunk)`
    // so unloaded chunks during boot, flying, or teleport NEVER falsely register as solid cave rock.
    constexpr double kRayDirs[5][3] = {
        {0.0, 1.0, 0.0},
        {0.55, 0.835, 0.0},
        {-0.55, 0.835, 0.0},
        {0.0, 0.835, 0.55},
        {0.0, 0.835, -0.55},
    };
    int blockedRays = 0;
    for (const auto& d : kRayDirs) {
        for (int step = 1; step <= 14; ++step) {
            const double dist = double(step);
            const Position pt{frame.eye[0] + d[0] * dist, frame.eye[1] + d[1] * dist, frame.eye[2] + d[2] * dist};
            const Cell vc = cellAt(pt);
            if (!known(game.world, chunkOf(vc))) break;
            if (materialAt(game.world, vc) != Material::Air) {
                ++blockedRays;
                break;
            }
        }
    }
    game.cachedAcoustics.overheadShelter = double(blockedRays) / 5.0;

    frame.acoustics = game.cachedAcoustics;

    // Authoritative local severe-weather telemetry: nearest live Hurricane / Cyclone / Supercell vortex,
    // physical saltation dust/sandstorm intensity, convective lightning activity, and visible Supercell tornado!
    const double windSpd = std::hypot(windLocal.x, windLocal.z);
    const auto& storms = game.nature.sphere.air.storms;
    const weather::StormCell* nearest = nullptr;
    double bestRatio = 1e9;
    double bestDist = 1e9;
    for (const auto& sc : storms) {
        if (sc.intensity < 0.08) continue;
        const double ang = std::acos(std::clamp(geometry::dot(uEye, sc.center), -1.0, 1.0));
        const double dist = ang * geometry::PlanetRadius;
        const double ratio = dist / std::max(sc.radiusOuter, 1.0);
        if (ratio < 1.25 && ratio < bestRatio) {
            bestRatio = ratio;
            bestDist = dist;
            nearest = &sc;
        }
    }

    StormFrame sf{};
    if (nearest) {
        sf.kind = nearest->kind == weather::StormKind::Hurricane ? 1
                : nearest->kind == weather::StormKind::Extratropical ? 2 : 3;
        sf.distance = bestDist;
        sf.radiusMax = nearest->radiusMax;
        sf.intensity = nearest->intensity * std::clamp(1.0 - bestRatio * 0.72, 0.0, 1.0);
        const double hemiSign = nearest->center.z >= 0.0 ? 1.0 : -1.0;
        sf.vorticity = hemiSign * nearest->intensity * (nearest->maxWind / std::max(nearest->radiusMax, 20000.0));
        if (nearest->kind == weather::StormKind::Hurricane) {
            // Calm eye drops hurricane fury to 0 inside r < 0.32 * Rmax; peaks fiercely across the eyewall band!
            const double rRatio = bestDist / std::max(nearest->radiusMax, 1.0);
            const double eyeCalm = std::clamp((rRatio - 0.32) / 0.32, 0.0, 1.0);
            const double eyewall = std::exp(-0.42 * std::pow(std::max(0.0, rRatio - 1.0), 1.4));
            const double windTerm = std::clamp((windSpd - 6.0) / 14.0, 0.0, 1.0);
            sf.hurricaneWind = eyeCalm * std::clamp((0.55 * eyewall + 0.65 * windTerm) * nearest->intensity, 0.0, 1.0);
        }
    }
    // Convective electrical lightning requires actual storm cloud overhead (never lightning from clear starry skies!).
    const double stormDeck = std::clamp((std::max(localCover, sample.cloudCover) - 0.28) / 0.42, 0.0, 1.0);

    // Observer-independent deterministic S² supercell tornado projection (DREV-017):
    // Sample every active supercell in simulation space and project the nearest funnel within 19.5 km view range.
    double bestTorDist = 19500.0;
    weather::SupercellTornado bestTor{};
    for (const auto& sc : sw.air.storms) {
        if (sc.kind != weather::StormKind::Supercell) continue;
        const weather::SupercellTornado cand = weather::sampleSupercellTornado(sc, game.calendar.seconds);
        if (!cand.active) continue;
        const double torDist = std::acos(std::clamp(geometry::dot(uEye, cand.unitPos), -1.0, 1.0)) * geometry::PlanetRadius;
        if (torDist < bestTorDist) {
            bestTorDist = torDist;
            bestTor = cand;
        }
    }
    if (bestTor.active) {
        const terrain::TerrainColumn tCol = planet::samplePlanetTerrain(game.nature.sphere, bestTor.unitPos);
        const double tFloor = std::max(tCol.ground, terrain::waterSurface(tCol));
        const geometry::Vec3 localTor = geometry::ecefToLocal(game.anchor, bestTor.unitPos * (geometry::PlanetRadius + tFloor));
        sf.tornadoStrength = bestTor.strength;
        sf.tornadoPos = {localTor.x, localTor.y, localTor.z};
        sf.tornadoRadius = bestTor.radius;
        sf.tornadoTouchdown = bestTor.touchdown;
        sf.tornadoRopeOut = bestTor.ropeOut;
        // Authoritative hemisphere spin sign from the active tornado's parent supercell (never overwritten by
        // another distant storm's vorticity; DREV-017).
        sf.vorticity = bestTor.spinSign * std::max(std::abs(sf.vorticity), 0.001);
    }

    // Strong gales outside named hurricanes (never inside a calm hurricane eye!) still impart gust feel.
    if (sf.kind != 1 && sf.hurricaneWind < 0.01 && windSpd > 10.0) {
        sf.hurricaneWind = std::clamp((windSpd - 10.0) / 16.0, 0.0, 0.65);
    }

    // Physical Bagnold saltation dust / sandstorm (haboob) on dry ice-free land under strong dry winds or storm outflows.
    const bool overWater = sample.waterDepth > 0.05;
    const bool icyGround = bedMat == Material::Snow || bedMat == Material::Ice;
    const bool aridGround = !overWater && !icyGround
        && (bedMat == Material::Sand || bedMat == Material::Regolith || bedMat == Material::Gravel
            || bedMat == Material::Sandstone || bedMat == Material::Silt);
    const double aridSoilW = (overWater || icyGround) ? 0.0
        : (aridGround ? 1.0 : (sample.precipitation * 3.6e6 < 0.25 && sample.humidity < 0.46 ? 0.80 : 0.0));
    const double dryAirW = std::clamp((0.54 - sample.humidity) / 0.20, 0.0, 1.0) * std::clamp((0.35 - localRainMmH) / 0.35, 0.0, 1.0);
    const double windLift = std::clamp((windSpd - 3.2) / 4.0, 0.0, 1.0);
    const double haboobOutflow = (nearest && nearest->kind != weather::StormKind::Hurricane) ? 0.65 * sf.intensity : 0.0;
    // sample.dust is physical kg/m³ (~1e-8 baseline, ~2.5e-5 in strong dust plumes).
    const double dustLoad = std::clamp(sample.dust / 2.5e-5, 0.0, 1.0);
    sf.dustStorm = std::clamp(
        aridSoilW * dryAirW * (0.95 * windLift + haboobOutflow + 0.55 * dustLoad * std::clamp((windSpd - 2.5) / 7.0, 0.0, 1.0)),
        0.0, 1.0);

    const double rainConv = std::clamp((localRainMmH - 2.2) / 12.0, 0.0, 1.0);
    const double warmConv = std::clamp((tempC - 2.0) / 16.0, 0.2, 1.0);
    const double stormBoost = sf.kind == 3 ? 0.85 * sf.intensity : (sf.kind == 1 ? 0.65 * sf.hurricaneWind : 0.0);
    sf.lightningRate = std::clamp((rainConv * warmConv * (0.45 + 0.55 * localCover) + stormBoost) * stormDeck, 0.0, 1.0);
    game.windX = windLocal.x;
    game.windZ = windLocal.z;
    game.lastStorm = sf;
    frame.storm = sf;

    // Live seismic ground motion (Joyner & Boore 1981 GMPE), bolide/airburst flash & blast (Collins et al. 2005),
    // and nearest visible Plinian eruption column (Mastin 2009).
    frame.geodynamics = {};
    const seismology::SeismicShaking shake = seismology::seismicShakingAt(sw.activeEvents, uEye, sw.instant.seconds);
    frame.geodynamics.seismicPgaG = shake.pgaG;
    frame.geodynamics.shakeIntensity = shake.intensity01;
    frame.geodynamics.nearestQuakeMw = shake.nearestMw;
    frame.geodynamics.nearestQuakeKm = shake.nearestKm;

    // Pass ECEF wind vector directly so downwind impact dust plume advection stays invariant across polar anchor rotations.
    const auto impFx = impacts::impactEffectAt(sw.activeImpacts, uEye, sw.instant.seconds, sample.wind, eyeAlt);
    frame.geodynamics.impactFlash = impFx.flashIntensity;
    if (impFx.flashIntensity > 0.005) {
        frame.geodynamics.impactDir = toPos(geometry::ecefVectorToLocal(game.anchor, impFx.flashDirEcef));
    }
    frame.geodynamics.impactBlastPa = impFx.blastOverpressurePa;
    frame.geodynamics.impactThermalWm2 = impFx.thermalFluxWm2;
    frame.geodynamics.impactTempRiseK = impFx.thermalTempRiseK;
    frame.geodynamics.impactDustKgM3 = impFx.dustPlumeKgM3;
    frame.geodynamics.shakeIntensity = std::max(frame.geodynamics.shakeIntensity, impFx.shakeIntensity);
    if (impFx.thermalTempRiseK > 0.0) {
        frame.weather.temperature += impFx.thermalTempRiseK;
    }
    if (impFx.dustPlumeKgM3 > 0.0) {
        frame.sphere.dust += impFx.dustPlumeKgM3;
        const double impDust01 = std::clamp(impFx.dustPlumeKgM3 / 1.5e-5, 0.0, 1.0);
        sf.dustStorm = std::clamp(std::max(sf.dustStorm, impDust01), 0.0, 1.0);
        game.lastStorm = sf;
        frame.storm = sf;
    }
    if (!game.emittedImpactBooms.empty()) {
        std::erase_if(game.emittedImpactBooms, [&](uint64_t id) {
            return std::none_of(sw.activeImpacts.begin(), sw.activeImpacts.end(),
                                [id](const impacts::ImpactEvent& ev) { return ev.id == id; });
        });
    }
    if (impFx.boomEventId != 0 && game.emittedImpactBooms.insert(impFx.boomEventId).second) {
        // Compute collapse rumble energy from full peak shockwave overpressure (independent of 180 ms onset ramp).
        const double peakShake = std::clamp(std::sqrt(std::max(0.0, impFx.boomPeakPa - 40.0) / 8000.0), 0.0, 1.0);
        const float boomEnergy = static_cast<float>(std::clamp(0.35 + 0.65 * peakShake, 0.35, 1.0));
        frame.impacts.push_back({frame.eye, Material::Basalt, boomEnergy, ImpactKind::Collapse});
    }

    const double weatherLightningRate = sf.lightningRate;
    const double volcanicAshCharge = projectVolcano(
        game, frame, uEye, localTemperature, localPressure, recentered || teleported || frame.timeJumped);
    if (volcanicAshCharge > 0.0) {
        sf.lightningRate = std::max(sf.lightningRate, volcanicAshCharge);
        game.lastStorm = sf;
        frame.storm = sf;
    }

    // Authoritative 3D lightning discharge emitter (consumed by @audio; available to @render).
    // Uses real-time `game.clock` delta (never floods during calendar timelapse) and places bolts in storm space.
    const double dtReal = (game.lightningClock >= 0.0) ? std::clamp(game.clock - game.lightningClock, 0.0, 0.25) : 0.0;
    game.lightningClock = game.clock;
    if (sf.lightningRate > 0.05 && !recentered && dtReal > 0.0) {
        game.lightningCooldown -= dtReal;
        if (game.lightningCooldown <= 0.0) {
            auto nextL = [&]() -> uint32_t {
                game.lightningRng = game.lightningRng * 1664525u + 1013904223u;
                return game.lightningRng;
            };
            auto rand01 = [&]() -> double { return double(nextL() >> 8) / 16777216.0; };
            const double rate = std::clamp(sf.lightningRate, 0.05, 1.0);
            game.lightningCooldown = (13.0 - 9.8 * rate) * (0.45 + 1.10 * rand01());

            const double az = rand01() * 6.283185307179586;
            const bool nearTornado = sf.tornadoStrength > 0.05;
            // Route 100% of strikes into the volcanic column when skies are clear, or share proportionally during storms.
            const double volcShare = (volcanicAshCharge > 0.05)
                ? (weatherLightningRate <= 0.05 ? 1.0 : volcanicAshCharge / (volcanicAshCharge + weatherLightningRate))
                : 0.0;
            const bool nearVolcano = !nearTornado && frame.geodynamics.eruptionVisible && rand01() < volcShare;
            const double dist = nearTornado
                ? (240.0 + 1300.0 * rand01())
                : (nearVolcano
                    ? (100.0 + std::min(frame.geodynamics.eruptionRadiusM * 0.25, 1800.0) * rand01())
                    : (380.0 + (4600.0 - 2400.0 * rate) * rand01()));
            const double cx = nearTornado ? sf.tornadoPos[0]
                            : (nearVolcano ? frame.geodynamics.eruptionPos[0] : frame.eye[0]);
            const double cz = nearTornado ? sf.tornadoPos[2]
                            : (nearVolcano ? frame.geodynamics.eruptionPos[2] : frame.eye[2]);
            const double bx = cx + std::cos(az) * dist;
            const double bz = cz + std::sin(az) * dist;

            bool sheetOnly = rand01() < 0.34;
            double cloudBase = 0.0;
            double channelH = 0.0;
            if (nearVolcano) {
                const double activeColH = frame.geodynamics.eruptionHeightM;
                const double maxSpan = std::min(activeColH * 0.55, 3600.0);
                const double baseFrac = sheetOnly ? (0.25 + 0.30 * rand01()) : (0.04 + 0.22 * rand01());
                cloudBase = frame.geodynamics.eruptionPos[1] + activeColH * baseFrac;
                channelH = std::min(activeColH * (0.92 - baseFrac), 750.0 + maxSpan * rand01());
            } else {
                const double baseY = nearTornado
                    ? sf.tornadoPos[1]
                    : standing.value_or(hasOcean ? sample.seaLevel : frame.eye[1]);
                cloudBase = baseY + (sheetOnly ? (1400.0 + 900.0 * rand01()) : 0.0);
                channelH = sheetOnly ? (1100.0 + 1400.0 * rand01()) : (2200.0 + 2400.0 * rand01());
            }
            // Slant upper channel along local wind shear so thunder acoustically sweeps across the sky!
            const double shearX = (nearVolcano ? frame.geodynamics.eruptionWindX : windLocal.x) * 45.0
                                + (rand01() - 0.5) * 1400.0;
            const double shearZ = (nearVolcano ? frame.geodynamics.eruptionWindZ : windLocal.z) * 45.0
                                + (rand01() - 0.5) * 1400.0;

            LightningBolt bolt{};
            bolt.base = {bx, cloudBase, bz};
            bolt.top = {bx + shearX, cloudBase + channelH, bz + shearZ};
            bolt.intensity = static_cast<float>(0.65 + 0.55 * rate * rand01());
            bolt.sheetOnly = sheetOnly;
            bolt.seed = nextL();
            frame.lightningBolts.push_back(bolt);
        }
    }
}

} // namespace derivean
