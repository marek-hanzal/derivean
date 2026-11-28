// Cohesive per-frame planetary sky, weather, celestial, wave & local severe-storm projection (~302 lines):
// Bridges authoritative S² atmosphere, clouds, global weather atlas, J2000 night sky, coastal wave spectrum,
// dust-storm saltation, convective lightning rate, and supercell tornado telemetry into Frame.
#include "game/type/WorldProjection.hpp"

#include "astronomy/fn/NightSky.hpp"
#include "game/fn/SphereClouds.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "water/fn/Waves.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {
namespace {

Position toPos(sim::Vec3 v) { return {v.x, v.y, v.z}; }

} // namespace

void projectSky(Game& game, Frame& frame, std::optional<double> standing, bool recentered) {
    const sim::Calendar& calendar = game.calendar;
    frame.calendar = calendar;
    frame.dayOfYear = sim::dayOfYear(calendar);
    frame.hour = sim::hourOfDay(calendar);

    const double groundY = standing.value_or(frame.eye[1] - PlayerEyeHeight);
    const sim::Vec3 ecefEye = sim::localToEcef(game.anchor, frame.eye[0], frame.eye[1], frame.eye[2]);
    const sim::Vec3 ecefGround = sim::localToEcef(game.anchor, frame.eye[0], groundY, frame.eye[2]);
    const sim::SphereSample sample = sim::sampleSphere(game.nature.sphere, ecefGround);

    const sim::Vec3 sunLocal = sim::ecefVectorToLocal(game.anchor, sample.sunDir);
    const sim::Vec3 moonLocal = sim::ecefVectorToLocal(game.anchor, sample.moonDir);
    const sim::Vec3 windLocal = sim::ecefVectorToLocal(game.anchor, sample.wind);

    frame.sun = toPos(sunLocal);
    frame.moon = toPos(moonLocal);

    // Refresh the 32x32 tangent WMO cloud projection & live global weather atlas on boot, recenter, skip, or every 3 s.
    const bool cloudsDue = recentered
        || game.cloudsEpoch != game.anchorEpoch
        || (game.clock - game.cloudsClock) >= 3.0
        || std::abs(game.calendar.seconds - game.cloudsCalendar) >= 60.0;
    if (cloudsDue) {
        const Position feet = game.physics.feet();
        frame.clouds = projectSphereClouds(game.nature.sphere, game.anchor, feet[0], feet[2], game.calendar.seconds);
        const auto& cf = frame.clouds->field;
        const int cx = std::clamp(int(std::floor((feet[0] - frame.clouds->origin[0]) / cf.cell)), 0, cf.size - 1);
        const int cz = std::clamp(int(std::floor((feet[2] - frame.clouds->origin[1]) / cf.cell)), 0, cf.size - 1);
        const size_t cidx = size_t(cz) * size_t(cf.size) + size_t(cx);
        const double clear = (1.0 - double(cf.band[0].cover[cidx]))
                           * (1.0 - double(cf.band[1].cover[cidx]))
                           * (1.0 - double(cf.band[2].cover[cidx]));
        game.mesoCloudCover = std::clamp(1.0 - clear, 0.0, 1.0);
        game.mesoRain = double(cf.rain[cidx]) * 3600.0;
        game.mesoSnow = double(cf.snow[cidx]) * 3600.0;
        game.mesoValid = true;
        game.cloudsClock = game.clock;
        game.cloudsCalendar = game.calendar.seconds;
        game.cloudsEpoch = game.anchorEpoch;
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
    game.waves = sim::computeWaveField(
        game.nature.sphere.sky, ecefGround, sample.seaLevel, windLocal.x, windLocal.z, game.clock,
        hasOcean ? 1.0 : 0.0, sample.pressure, liquidRainMmH, chem);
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
        if (nearest->kind == sim::StormKind::Supercell && bestRatio < 0.95 && nearest->intensity > 0.30) {
            // Storm-anchored ECEF mesocyclone tornado track: drifts continuously in the storm's own tangent frame
            // (immune to local wind fluctuations and floating-origin recentering) so approaching a Supercell
            // exposes a true, stationary-ground-tracked twisting 3D funnel touching the surface.
            const double coreW = std::clamp((0.95 - bestRatio) / 0.55, 0.0, 1.0) * std::clamp((nearest->intensity - 0.28) / 0.45, 0.0, 1.0);
            const sim::Vec3 cUp = sim::normalized(nearest->center);
            const sim::Vec3 refAxis = std::abs(cUp.z) < 0.9 ? sim::Vec3{0.0, 0.0, 1.0} : sim::Vec3{1.0, 0.0, 0.0};
            const sim::Vec3 sEast = sim::normalized(sim::cross(refAxis, cUp));
            const sim::Vec3 sNorth = sim::cross(cUp, sEast);
            // Smooth storm-local projection of eye relative to storm center.
            const sim::Vec3 relSphere = uEye - cUp * sim::dot(uEye, cUp);
            const double eyeSX = sim::dot(relSphere, sEast) * sim::PlanetRadius;
            const double eyeSY = sim::dot(relSphere, sNorth) * sim::PlanetRadius;
            const double cellSpan = 3200.0;
            const double trackPhase = double(nearest->seed & 255ULL) * 0.13;
            const double driftAng = double((nearest->seed >> 8) & 255ULL) * (6.2831853 / 256.0);
            const double tStorm = game.calendar.seconds;
            const double driftX = std::fmod(std::cos(driftAng) * 6.5 * tStorm, cellSpan);
            const double driftY = std::fmod(std::sin(driftAng) * 6.5 * tStorm, cellSpan);
            const double cellX = std::floor((eyeSX - driftX) / cellSpan + 0.5) * cellSpan + driftX;
            const double cellY = std::floor((eyeSY - driftY) / cellSpan + 0.5) * cellSpan + driftY;
            const double torSX = cellX + std::sin(tStorm * 0.003 + trackPhase) * 240.0;
            const double torSY = cellY + std::cos(tStorm * 0.0026 + trackPhase * 1.7) * 240.0;
            const sim::Vec3 uTor = sim::normalized(cUp * sim::PlanetRadius + sEast * torSX + sNorth * torSY);
            const sim::SphereTerrainColumn tCol = sim::sampleSphereTerrain(game.nature.sphere.planet, uTor);
            const double tFloor = tCol.oceanConnected ? std::max(tCol.ground, tCol.seaLevel) : tCol.ground;
            const sim::Vec3 localTor = sim::ecefToLocal(game.anchor, uTor * (sim::PlanetRadius + tFloor));
            sf.tornadoStrength = coreW;
            sf.tornadoPos = {localTor.x, localTor.y, localTor.z};
            sf.tornadoRadius = 16.0 + 18.0 * coreW;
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

    // Convective electrical lightning requires actual storm cloud overhead (never lightning from clear starry skies!).
    const double stormDeck = std::clamp((std::max(localCover, sample.cloudCover) - 0.28) / 0.42, 0.0, 1.0);
    const double rainConv = std::clamp((localRainMmH - 2.2) / 12.0, 0.0, 1.0);
    const double warmConv = std::clamp((tempC - 2.0) / 16.0, 0.2, 1.0);
    const double stormBoost = sf.kind == 3 ? 0.85 * sf.intensity : (sf.kind == 1 ? 0.65 * sf.hurricaneWind : 0.0);
    sf.lightningRate = std::clamp((rainConv * warmConv * (0.45 + 0.55 * localCover) + stormBoost) * stormDeck, 0.0, 1.0);
    sf.tornadoStrength *= stormDeck;
    game.windX = windLocal.x;
    game.windZ = windLocal.z;
    game.lastStorm = sf;
    frame.storm = sf;
}

} // namespace derivean
