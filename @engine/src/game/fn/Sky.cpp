// Cohesive per-frame planetary sky, weather, celestial, wave & local severe-storm projection (~477 lines):
// Bridges authoritative S² atmosphere, clouds, global weather atlas, J2000 night sky, coastal wave spectrum,
// dust-storm saltation, convective lightning rate, and supercell tornado telemetry into Frame.
#include "game/type/WorldProjection.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/NightSky.hpp"
#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Tide.hpp"
#include "game/fn/SphereClouds.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "water/fn/Waves.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {
namespace {

Position toPos(sim::Vec3 v) { return {v.x, v.y, v.z}; }

void applyCloudProjection(Game& game, Frame& frame, CloudProjection proj, Position feet, double calendarSec) {
    const auto& cf = proj.field;
    const int cx = std::clamp(int(std::floor((feet[0] - proj.origin[0]) / cf.cell)), 0, cf.size - 1);
    const int cz = std::clamp(int(std::floor((feet[2] - proj.origin[1]) / cf.cell)), 0, cf.size - 1);
    const size_t cidx = size_t(cz) * size_t(cf.size) + size_t(cx);
    const double clear = (1.0 - double(cf.band[0].cover[cidx]))
                       * (1.0 - double(cf.band[1].cover[cidx]))
                       * (1.0 - double(cf.band[2].cover[cidx]));
    game.mesoCloudCover = std::clamp(1.0 - clear, 0.0, 1.0);
    game.mesoRain = double(cf.rain[cidx]) * 3600.0;
    game.mesoSnow = double(cf.snow[cidx]) * 3600.0;
    game.mesoValid = true;
    game.cloudsCalendar = calendarSec;
    game.cloudsEpoch = game.anchorEpoch;
    frame.clouds = std::move(proj);
}

} // namespace

void projectSky(Game& game, Frame& frame, std::optional<double> standing, bool recentered,
                const sim::SphereTerrainColumn* groundColumn) {
    const sim::Calendar& calendar = game.calendar;
    frame.calendar = calendar;
    frame.dayOfYear = sim::dayOfYear(calendar);
    frame.hour = sim::hourOfDay(calendar);
    const sim::SphereWorld& sw = game.nature.sphere;
    frame.calendarEpoch = sw.instant.epoch;
    frame.utcHour = sim::meanSolarTime(sw.sky, {1.0, 0.0, 0.0});
    frame.equationOfTime = sim::equationOfTime(sw.sky);
    frame.solarDay = sim::solarDay(sw.sky.deep.siderealDay);

    const double groundY = standing.value_or(frame.eye[1] - PlayerEyeHeight);
    const sim::Vec3 ecefEye = sim::localToEcef(game.anchor, frame.eye[0], frame.eye[1], frame.eye[2]);
    const sim::Vec3 ecefGround = sim::localToEcef(game.anchor, frame.eye[0], groundY, frame.eye[2]);
    const sim::SphereSample sample = sim::sampleSphere(game.nature.sphere, ecefGround, &game.terrainCellHint, groundColumn);

    // Topocentric directions from ecefEye match nightSkyAt() / sunCoverage() eclipse geometry exactly (DREV-030).
    const sim::Vec3 eyeSunDir = sim::normalized(sw.sky.sun - ecefEye);
    const sim::Vec3 eyeMoonDir = sim::moonDirection(sw.sky, ecefEye);
    const sim::Vec3 sunLocal = sim::ecefVectorToLocal(game.anchor, eyeSunDir);
    const sim::Vec3 moonLocal = sim::ecefVectorToLocal(game.anchor, eyeMoonDir);
    const sim::Vec3 windLocal = sim::ecefVectorToLocal(game.anchor, sample.wind);

    frame.sun = toPos(sunLocal);
    frame.moon = toPos(moonLocal);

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
            applyCloudProjection(game, frame, std::move(latest->projection), game.physics.feet(), latest->calendar);
        }
    }

    // Boot, recenter/teleport, or large calendar skip (+1 h / +1 day) runs synchronously so the first/skipped
    // frame has immediate clouds; periodic 3 s refreshes run asynchronously on Nature's worker pool (zero CPU hitch!).
    const bool cloudsSyncDue = !game.mesoValid
        || recentered
        || game.cloudsEpoch != game.anchorEpoch
        || std::abs(game.calendar.seconds - game.cloudsCalendar) >= 60.0;
    const bool cloudsAsyncDue = !cloudsSyncDue && (game.clock - game.cloudsClock) >= 3.0;
    if (cloudsSyncDue) {
        const Position feet = game.physics.feet();
        ++game.cloudJobs.tickets;
        game.cloudJobs.inFlight = false;
        game.cloudsClock = game.clock;
        applyCloudProjection(
            game, frame,
            projectSphereClouds(game.nature.sphere, game.anchor, feet[0], feet[2], game.calendar.seconds),
            feet, game.calendar.seconds);
    } else if (cloudsAsyncDue && !game.cloudJobs.inFlight) {
        const Position feet = game.physics.feet();
        game.cloudsClock = game.clock;
        if (game.nature.crew && game.nature.planetSnapshot && game.cloudJobs.finished) {
            const uint64_t ticket = ++game.cloudJobs.tickets;
            const uint64_t epoch = game.anchorEpoch;
            const double calSec = game.calendar.seconds;
            const sim::TangentAnchor anchor = game.anchor;
            auto planetSnap = game.nature.planetSnapshot;
            auto airSnap = std::make_shared<sim::SpectralAir>(game.nature.sphere.air);
            auto mailbox = game.cloudJobs.finished;
            game.cloudJobs.inFlight = true;
            game.nature.crew->submit([ticket, epoch, calSec, anchor, feet, planetSnap = std::move(planetSnap),
                                      airSnap = std::move(airSnap), mailbox = std::move(mailbox)]() mutable {
                mailbox->post(CloudJobResult{
                    ticket, epoch, calSec, feet,
                    projectSphereClouds(*planetSnap, *airSnap, anchor, feet[0], feet[2], calSec),
                });
            }, 0);
        } else {
            ++game.cloudJobs.tickets;
            applyCloudProjection(
                game, frame,
                projectSphereClouds(game.nature.sphere, game.anchor, feet[0], feet[2], game.calendar.seconds),
                feet, game.calendar.seconds);
        }
    }

    // Only repack and transmit the 65 KB global weather atlas + active storm pins when the T42 atmosphere stepped.
    const double airTime = game.nature.sphere.air.timeSeconds;
    if (airTime != game.weatherMapAirTime) {
        GlobalWeatherMap gw{
            sim::GlobalWeatherWidth,
            sim::GlobalWeatherHeight,
            sim::packGlobalWeatherMap(game.nature.sphere.air),
            {},
        };
        gw.storms.reserve(game.nature.sphere.air.storms.size());
        for (const auto& sc : game.nature.sphere.air.storms) {
            if (sc.intensity < 0.18) continue;
            const int kind = sc.kind == sim::StormKind::Hurricane ? 1
                           : sc.kind == sim::StormKind::Extratropical ? 2 : 3;
            gw.storms.push_back({
                kind,
                {sc.center.x, sc.center.y, sc.center.z},
                sc.intensity,
                sc.radiusMax * 0.001,
                sc.radiusOuter * 0.001,
                sc.maxWind,
            });
        }
        frame.globalWeather = std::move(gw);
        game.weatherMapAirTime = airTime;
    }

    const double precipMmH = game.mesoValid ? (game.mesoRain + game.mesoSnow) : (sample.precipitation * 3.6e6);
    const double localRainMmH = game.mesoValid ? game.mesoRain : (sample.precipitation * 3.6e6 * (1.0 - sample.snowShare));
    const double localSnowMmH = game.mesoValid ? game.mesoSnow : (sample.precipitation * 3.6e6 * sample.snowShare);
    const double localCover = game.mesoValid ? game.mesoCloudCover : sample.cloudCover;
    const double tempC = sample.temperature - 273.15;
    const double snowPack = tempC < 0.0 ? std::min(120.0, precipMmH * 12.0 + (sample.surface == Material::Snow ? 40.0 : 0.0)) : 0.0;
    frame.weather = {
        tempC,
        localRainMmH,
        localSnowMmH,
        windLocal.x,
        windLocal.z,
        localCover,
        sample.humidity,
        sample.pressure,
        snowPack,
        0.0,
    };

    const double eyeAlt = sim::length(ecefEye) - sim::PlanetRadius;
    frame.sphere = {
        sim::PlanetRadius,
        sample.seaLevel,
        toPos(ecefEye),
        sample.latitude,
        sample.longitude,
        eyeAlt,
        toPos(game.anchor.up),
        toPos(game.anchor.east),
        toPos(game.anchor.south),
        sample.digFloor,
        sample.dust,
        sample.solarIrradiance,
        recentered,
    };

    // Authoritative S2 night-sky projection (J2000 vault, planets, comets, IMO meteor showers, Moon eclipses, OVATION aurora).
    const sim::NightSkyState ns = sim::nightSkyAt(
        game.nature.sphere.instant, game.nature.sphere.sky, ecefEye, sim::PlanetRadius, game.nature.sphere.planet.seed);
    CelestialFrame& c = frame.celestial;
    c.j2000X = toPos(sim::ecefVectorToLocal(game.anchor, ns.j2000X));
    c.j2000Y = toPos(sim::ecefVectorToLocal(game.anchor, ns.j2000Y));
    c.j2000Z = toPos(sim::ecefVectorToLocal(game.anchor, ns.j2000Z));
    c.j2000EcefX = toPos(ns.j2000X);
    c.j2000EcefY = toPos(ns.j2000Y);
    c.j2000EcefZ = toPos(ns.j2000Z);
    c.earthApex = toPos(sim::ecefVectorToLocal(game.anchor, ns.earthApex));
    c.moonSunward = toPos(sim::ecefVectorToLocal(game.anchor, ns.moonSunward));
    c.moonIllumination = ns.moonIllumination;
    c.moonAngularRadius = ns.moonAngularRadius;
    c.lunarEclipsePenumbra = ns.lunarEclipsePenumbra;
    c.lunarEclipseUmbra = ns.lunarEclipseUmbra;
    c.solarEclipseCoverage = ns.solarEclipseCoverage;

    for (size_t i = 0; i < ns.planets.size(); ++i) {
        const auto& p = ns.planets[i];
        c.planets[i] = {p.id, toPos(sim::ecefVectorToLocal(game.anchor, p.dir)), toPos(p.dir), p.magnitude, p.bv};
    }
    c.comets.clear();
    c.comets.reserve(ns.comets.size());
    for (const auto& cm : ns.comets) {
        c.comets.push_back({
            cm.id,
            toPos(sim::ecefVectorToLocal(game.anchor, cm.dir)),
            toPos(sim::ecefVectorToLocal(game.anchor, cm.ionTailDir)),
            toPos(sim::ecefVectorToLocal(game.anchor, cm.dustTailDir)),
            cm.magnitude,
            cm.tailRad,
        });
    }
    c.showers.clear();
    c.showers.reserve(ns.showers.size());
    for (const auto& sh : ns.showers) {
        c.showers.push_back({
            sh.id,
            toPos(sim::ecefVectorToLocal(game.anchor, sh.radiantDir)),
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

    // Authoritative sea/lake wave spectrum, astronomical Moon+Sun tide, inverse barometer storm surge,
    // liquid raindrop ripple intensity, local biogeochemical water optics, and active radial impulses.
    const bool hasOcean = game.nature.sphere.planet.surfaceWater > 0.0 && sample.seaLevel > -50000.0;
    const double liquidRainMmH = localRainMmH;
    const Material bedMat = sample.surface;
    const double sedTurb =
        (bedMat == Material::Clay || bedMat == Material::Silt || bedMat == Material::Mudstone) ? 0.72
        : (bedMat == Material::Soil || bedMat == Material::Shale || bedMat == Material::Till) ? 0.42
        : (bedMat == Material::Sand) ? 0.08
        : 0.02;
    const double carb =
        (bedMat == Material::Chalk || bedMat == Material::Limestone || bedMat == Material::Travertine || bedMat == Material::Marble)
            ? 0.85
            : (bedMat == Material::Sand ? 0.25 : 0.0);
    const double ironMin =
        std::clamp(sample.geotherm * 6.0 + sample.magmaShare * 0.9
            + ((bedMat == Material::IronFormation || bedMat == Material::Sinter || bedMat == Material::Hyaloclastite) ? 0.55 : 0.0),
            0.0, 1.0);
    const sim::WaterChemistry chem{
        tempC,
        sample.salinity > 0.0 ? sample.salinity : game.nature.sphere.planet.salinity,
        sedTurb,
        carb,
        ironMin,
        game.nature.sphere.planet.time * 1e-9,
        sample.waterDepth,
    };
    sim::pruneWaveImpulses(game.waveImpulses, game.clock);
    const double tideMean = hasOcean ? sim::wetTideMean(sw.sky, sw.planet.tideMoments) : 0.0;
    game.waves = sim::computeWaveField(
        sw.sky, ecefGround, sample.seaLevel, windLocal.x, windLocal.z, game.clock,
        hasOcean ? 1.0 : 0.0, sample.seaLevelPressure, liquidRainMmH, chem, tideMean);
    game.waves.impulses = game.waveImpulses;
    game.waterEnv = {
        true,
        tempC,
        sample.humidity,
        std::hypot(windLocal.x, windLocal.z),
        sample.solarIrradiance,
    };
    frame.waves = {
        game.waves.tideHeight,
        game.waves.barometricSurge,
        game.waves.rainIntensity,
        game.waves.springNeap,
        game.waves.windSpeed,
        game.waves.waveEnergy,
        game.waves.significantHeight,
        game.waves.time,
        game.waves.seaLevel,
        game.waves.absorption,
        game.waves.scatter,
        game.waves.components,
        game.waves.impulses,
    };

    // Authoritative local severe-weather telemetry: nearest live Hurricane / Cyclone / Supercell vortex,
    // physical saltation dust/sandstorm intensity, convective lightning activity, and visible Supercell tornado!
    const double windSpd = std::hypot(windLocal.x, windLocal.z);
    const sim::Vec3 uEye = sim::normalized(ecefGround);
    const auto& storms = game.nature.sphere.air.storms;
    const sim::StormCell* nearest = nullptr;
    double bestRatio = 1e9;
    double bestDist = 1e9;
    for (const auto& sc : storms) {
        if (sc.intensity < 0.08) continue;
        const double ang = std::acos(std::clamp(sim::dot(uEye, sc.center), -1.0, 1.0));
        const double dist = ang * sim::PlanetRadius;
        const double ratio = dist / std::max(sc.radiusOuter, 1.0);
        if (ratio < 1.25 && ratio < bestRatio) {
            bestRatio = ratio;
            bestDist = dist;
            nearest = &sc;
        }
    }

    StormFrame sf{};
    if (nearest) {
        sf.kind = nearest->kind == sim::StormKind::Hurricane ? 1
                : nearest->kind == sim::StormKind::Extratropical ? 2 : 3;
        sf.distance = bestDist;
        sf.radiusMax = nearest->radiusMax;
        sf.intensity = nearest->intensity * std::clamp(1.0 - bestRatio * 0.72, 0.0, 1.0);
        const double hemiSign = nearest->center.z >= 0.0 ? 1.0 : -1.0;
        sf.vorticity = hemiSign * nearest->intensity * (nearest->maxWind / std::max(nearest->radiusMax, 20000.0));
        if (nearest->kind == sim::StormKind::Hurricane) {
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

    // Persistent, continuous S² Supercell tornado lifecycle (NO periodic grid-cell teleports!):
    // Wall cloud lowers -> condensation funnel descends to touchdown -> mature EF-3..EF-5 continuous ground track ->
    // sinuous rope-out thinning & upward retraction -> brief calm before next mesocyclone cycle.
    const auto smooth01 = [](double a, double b, double x) {
        const double t = std::clamp((x - a) / std::max(b - a, 1e-9), 0.0, 1.0);
        return t * t * (3.0 - 2.0 * t);
    };
    auto& tor = game.tornado;
    const double tStorm = game.calendar.seconds;
    const bool supercellSupport = nearest && nearest->kind == sim::StormKind::Supercell && bestRatio < 1.0 && nearest->intensity > 0.25 && stormDeck > 0.15;
    const double targetSupport = supercellSupport
        ? std::clamp((1.0 - bestRatio) / 0.55, 0.0, 1.0) * std::clamp((nearest->intensity - 0.22) / 0.48, 0.0, 1.0) * stormDeck
        : 0.0;

    if (tor.active) {
        const double rawDt = tStorm - tor.lastSec;
        if (rawDt < -1.0 || rawDt > 1800.0) {
            // Large calendar jump (+1 day / +1 season): retire cleanly so a fresh cycle can form.
            tor.active = false;
            tor.envelope = 0.0;
            tor.pauseUntilSec = tStorm;
        }
    }

    if (!tor.active && supercellSupport && targetSupport > 0.18 && tStorm >= tor.pauseUntilSec) {
        const uint64_t h = (nearest->seed * 6364136223846793005ULL + uint64_t(tor.cycle) * 1442695040888963407ULL + 0x9e3779b97f4a7c15ULL);
        const double az = double(h & 1023ULL) * (6.2831853 / 1024.0);
        const double driftAng = double((h >> 10) & 1023ULL) * (6.2831853 / 1024.0);
        const double spawnDist = 720.0 + double((h >> 20) & 511ULL) * 1.4; // 720..1435 m from player
        const sim::Vec3 refAxis = std::abs(uEye.z) < 0.9 ? sim::Vec3{0.0, 0.0, 1.0} : sim::Vec3{1.0, 0.0, 0.0};
        const sim::Vec3 pEast = sim::normalized(sim::cross(refAxis, uEye));
        const sim::Vec3 pNorth = sim::cross(uEye, pEast);
        const sim::Vec3 offset = pEast * (std::cos(az) * spawnDist) + pNorth * (std::sin(az) * spawnDist);
        tor.unitPos = sim::normalized(uEye * sim::PlanetRadius + offset);
        tor.velDir = sim::normalized(pEast * std::cos(driftAng) + pNorth * std::sin(driftAng));
        tor.driftSpeed = 5.5 + double((h >> 29) & 63ULL) * 0.09; // 5.5..11.2 m/s
        tor.birthSec = tStorm;
        tor.durationSec = 180.0 + double((h >> 35) & 127ULL) * 1.4; // 3..6 minutes continuous lifetime
        tor.lastSec = tStorm;
        tor.stormSeed = nearest->seed;
        tor.peakRadius = 17.0 + double((h >> 42) & 31ULL) * 0.55;
        tor.envelope = 0.05;
        tor.touchdown = 0.0;
        tor.ropeOut = 0.0;
        tor.spinSign = nearest->center.z >= 0.0 ? 1.0 : -1.0;
        tor.active = true;
    }

    if (tor.active) {
        const double dtSec = std::clamp(tStorm - tor.lastSec, 0.0, 120.0);
        tor.lastSec = tStorm;
        // Continuous smooth advection across S² with subtle organic meandering (zero grid-cell snapping!).
        if (dtSec > 0.0) {
            const sim::Vec3 tRight = sim::normalized(sim::cross(tor.velDir, tor.unitPos));
            const double steer = std::sin((tStorm - tor.birthSec) * 0.055 + double(tor.cycle) * 1.7) * 0.012 * dtSec;
            tor.velDir = sim::normalized(tor.velDir + tRight * steer);
            // Keep velDir strictly tangent to S² at the updated position.
            tor.unitPos = sim::normalized(tor.unitPos + tor.velDir * (tor.driftSpeed * dtSec / sim::PlanetRadius));
            tor.velDir = sim::normalized(tor.velDir - tor.unitPos * sim::dot(tor.velDir, tor.unitPos));
        }

        const double u = (tStorm - tor.birthSec) / std::max(tor.durationSec, 30.0);
        const double torDist = std::acos(std::clamp(sim::dot(uEye, tor.unitPos), -1.0, 1.0)) * sim::PlanetRadius;
        const bool losingSupport = !supercellSupport || targetSupport < 0.08 || torDist > 15000.0;

        // Smooth envelope easing prevents abrupt 1-frame pop-outs when storm intensity fluctuates.
        const double envTarget = losingSupport ? 0.0 : std::max(0.35, targetSupport);
        const double envStep = std::max(dtSec, 1.0 / 60.0) / (losingSupport ? 16.0 : 8.0);
        if (tor.envelope < envTarget) tor.envelope = std::min(envTarget, tor.envelope + envStep);
        else tor.envelope = std::max(envTarget, tor.envelope - envStep);

        // 3-stage visible lifecycle: genesis (0..0.22) -> mature wedge (0.22..0.75) -> rope-out death (0.75..1.00).
        const double genesisWall = smooth01(0.0, 0.14, u);
        const double genesisDrop = smooth01(0.04, 0.22, u);
        const double deathRope = smooth01(0.75, 0.98, u);
        const double deathRetract = smooth01(0.82, 0.97, u);
        const double deathWall = 1.0 - smooth01(0.86, 1.00, u);
        // If support is lost early, transition gracefully into rope-out dissipation instead of vanishing.
        const double earlyRope = losingSupport ? (1.0 - tor.envelope) : 0.0;
        const double rope = std::clamp(std::max(deathRope, earlyRope), 0.0, 1.0);
        const double drop = std::clamp(genesisDrop * (1.0 - deathRetract) * (1.0 - 0.85 * earlyRope), 0.0, 1.0);
        const double wallStrength = std::clamp(genesisWall * deathWall * tor.envelope, 0.0, 1.0);

        tor.touchdown = drop;
        tor.ropeOut = rope;

        if (u >= 1.0 || torDist > 19500.0 || (losingSupport && tor.envelope <= 0.008)) {
            tor.active = false;
            tor.envelope = 0.0;
            tor.touchdown = 0.0;
            tor.ropeOut = 0.0;
            ++tor.cycle;
            tor.pauseUntilSec = tStorm + 25.0; // brief ~25 s breather before next funnel forms
        } else {
            const sim::SphereTerrainColumn tCol = sim::sampleSphereTerrain(game.nature.sphere.planet, tor.unitPos);
            const double tFloor = tCol.oceanConnected ? std::max(tCol.ground, tCol.seaLevel) : tCol.ground;
            const sim::Vec3 localTor = sim::ecefToLocal(game.anchor, tor.unitPos * (sim::PlanetRadius + tFloor));
            sf.tornadoStrength = wallStrength;
            sf.tornadoPos = {localTor.x, localTor.y, localTor.z};
            sf.tornadoRadius = tor.peakRadius * (0.45 + 0.55 * drop) * (1.0 - 0.60 * rope);
            sf.tornadoTouchdown = drop;
            sf.tornadoRopeOut = rope;
            if (sf.vorticity == 0.0) sf.vorticity = tor.spinSign * 0.001;
        }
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
    const double haboobOutflow = (nearest && nearest->kind != sim::StormKind::Hurricane) ? 0.65 * sf.intensity : 0.0;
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
}

} // namespace derivean
