// Cohesive N-API Frame serializer (~342 lines): marshals authoritative C++ Frame snapshots (player, sky,
// celestial/aurora, weather, wave spectrum + impulses, and chunk diffs) into JS objects without allocation churn.
#include "convert.hpp"

#include <algorithm>

namespace derivean {
namespace {

Napi::Array coordinates(Napi::Env env, Cell cell) {
    return numbers(env, std::array{cell.x, cell.y, cell.z});
}

Napi::Object chunkMesh(Napi::Env env, const ChunkMesh& value) {
    auto chunk = Napi::Object::New(env);
    chunk["key"] = coordinates(env, value.key);
    chunk["origin"] = numbers(env, value.origin);
    return chunk;
}

void sky(Napi::Env env, const Frame& frame, Napi::Object output) {
    auto calendar = Napi::Object::New(env);
    calendar["era"] = frame.calendar.era;
    calendar["seconds"] = frame.calendar.seconds;
    calendar["dayOfYear"] = frame.dayOfYear;
    calendar["hour"] = frame.hour;
    calendar["epoch"] = frame.calendarEpoch;
    calendar["utcHour"] = frame.utcHour;
    calendar["equationOfTime"] = frame.equationOfTime;
    calendar["solarDay"] = frame.solarDay;
    calendar["jumped"] = frame.timeJumped;
    output["calendar"] = calendar;
    output["sun"] = numbers(env, frame.sun);
    output["moon"] = numbers(env, frame.moon);

    auto weather = Napi::Object::New(env);
    weather["temperature"] = frame.weather.temperature;
    weather["rain"] = frame.weather.rain;
    weather["snow"] = frame.weather.snow;
    weather["wind"] = numbers(env, std::array{frame.weather.windX, frame.weather.windZ});
    weather["cloudCover"] = frame.weather.cloudCover;
    weather["humidity"] = frame.weather.humidity;
    weather["pressure"] = frame.weather.pressure;
    weather["snowpack"] = frame.weather.snowpack;
    weather["lag"] = frame.weather.lag;
    output["weather"] = weather;
    if (frame.clouds) {
        const auto& src = *frame.clouds;
        const auto& cf = src.field;
        auto clouds = Napi::Object::New(env);
        clouds["origin"] = numbers(env, src.origin);
        clouds["cell"] = cf.cell;
        clouds["cells"] = cf.size;
        clouds["time"] = src.time;
        auto bands = Napi::Array::New(env, cf.band.size());
        for (size_t b = 0; b < cf.band.size(); ++b) {
            const auto& ch = cf.band[b];
            auto band = Napi::Object::New(env);
            band["cover"] = packed(env, ch.cover);
            band["base"] = packed(env, ch.base);
            band["top"] = packed(env, ch.top);
            band["depth"] = packed(env, ch.opticalDepth);
            band["ice"] = packed(env, ch.iceShare);
            band["windX"] = packed(env, ch.windX);
            band["windZ"] = packed(env, ch.windZ);
            band["genus"] = packed(env, ch.genus);
            bands[uint32_t(b)] = band;
        }
        clouds["bands"] = bands;
        clouds["heaping"] = packed(env, cf.heaping);
        clouds["rain"] = packed(env, cf.rain);
        clouds["snow"] = packed(env, cf.snow);
        clouds["snowpack"] = packed(env, src.snowpack);
        clouds["snowLadder"] = packed(env, cf.snowLadder);
        clouds["snowLine"] = packed(env, cf.snowLine);
        clouds["seaLevel"] = cf.seaLevel;
        clouds["aerosolDepth"] = packed(env, cf.aerosolDepth);
        clouds["hazeDepth"] = packed(env, cf.hazeDepth);
        clouds["hazeTop"] = packed(env, cf.hazeTop);
        clouds["hazeThickness"] = cf.hazeThickness;
        clouds["hazeColour"] = packed(env, cf.hazeColour);
        clouds["ashAloft"] = packed(env, cf.ashAloft);
        clouds["ashLevel"] = packed(env, cf.ashLevel);
        output["clouds"] = clouds;
    } else {
        output["clouds"] = env.Null();
    }
    if (frame.globalWeather) {
        auto gw = Napi::Object::New(env);
        gw["width"] = frame.globalWeather->width;
        gw["height"] = frame.globalWeather->height;
        gw["data"] = packed(env, frame.globalWeather->data);
        gw["storms"] = project(env, frame.globalWeather->storms, [](Napi::Env env, const GlobalStormMarker& s) {
            auto obj = Napi::Object::New(env);
            obj["kind"] = s.kind;
            obj["center"] = numbers(env, s.center);
            obj["intensity"] = s.intensity;
            obj["radiusMaxKm"] = s.radiusMaxKm;
            obj["radiusOuterKm"] = s.radiusOuterKm;
            obj["maxWind"] = s.maxWind;
            return obj;
        });
        output["globalWeather"] = gw;
    } else {
        output["globalWeather"] = env.Null();
    }

    auto sphere = Napi::Object::New(env);
    sphere["radius"] = frame.sphere.radius;
    sphere["seaLevel"] = frame.sphere.seaLevel;
    sphere["ecefEye"] = numbers(env, frame.sphere.ecefEye);
    sphere["latitude"] = frame.sphere.latitude;
    sphere["longitude"] = frame.sphere.longitude;
    sphere["altitude"] = frame.sphere.altitude;
    sphere["up"] = numbers(env, frame.sphere.up);
    sphere["east"] = numbers(env, frame.sphere.east);
    sphere["south"] = numbers(env, frame.sphere.south);
    sphere["digFloor"] = frame.sphere.digFloor;
    sphere["dust"] = frame.sphere.dust;
    sphere["solarIrradiance"] = frame.sphere.solarIrradiance;
    sphere["recentered"] = frame.sphere.recentered;
    output["sphere"] = sphere;

    const auto& c = frame.celestial;
    auto celestial = Napi::Object::New(env);
    celestial["j2000X"] = numbers(env, c.j2000X);
    celestial["j2000Y"] = numbers(env, c.j2000Y);
    celestial["j2000Z"] = numbers(env, c.j2000Z);
    celestial["j2000EcefX"] = numbers(env, c.j2000EcefX);
    celestial["j2000EcefY"] = numbers(env, c.j2000EcefY);
    celestial["j2000EcefZ"] = numbers(env, c.j2000EcefZ);
    celestial["earthApex"] = numbers(env, c.earthApex);
    celestial["moonSunward"] = numbers(env, c.moonSunward);
    celestial["moonIllumination"] = c.moonIllumination;
    celestial["moonAngularRadius"] = c.moonAngularRadius;
    celestial["lunarEclipsePenumbra"] = c.lunarEclipsePenumbra;
    celestial["lunarEclipseUmbra"] = c.lunarEclipseUmbra;
    celestial["solarEclipseCoverage"] = c.solarEclipseCoverage;
    celestial["planets"] = project(env, c.planets, [](Napi::Env env, const CelestialPlanet& p) {
        auto obj = Napi::Object::New(env);
        obj["id"] = p.id;
        obj["dir"] = numbers(env, p.dir);
        obj["ecefDir"] = numbers(env, p.ecefDir);
        obj["magnitude"] = p.magnitude;
        obj["bv"] = p.bv;
        return obj;
    });
    celestial["comets"] = project(env, c.comets, [](Napi::Env env, const CelestialComet& cm) {
        auto obj = Napi::Object::New(env);
        obj["id"] = cm.id;
        obj["dir"] = numbers(env, cm.dir);
        obj["ionTail"] = numbers(env, cm.ionTail);
        obj["dustTail"] = numbers(env, cm.dustTail);
        obj["magnitude"] = cm.magnitude;
        obj["tailRad"] = cm.tailRad;
        return obj;
    });
    celestial["showers"] = project(env, c.showers, [](Napi::Env env, const CelestialShower& sh) {
        auto obj = Napi::Object::New(env);
        obj["id"] = sh.id;
        obj["radiant"] = numbers(env, sh.radiant);
        obj["zhr"] = sh.zhr;
        obj["speedKmS"] = sh.speedKmS;
        obj["popIndex"] = sh.popIndex;
        return obj;
    });
    auto aurora = Napi::Object::New(env);
    aurora["dipoleNorthEcef"] = numbers(env, c.aurora.dipoleNorthEcef);
    aurora["kp"] = c.aurora.kp;
    aurora["ovalLatRad"] = c.aurora.ovalLatRad;
    aurora["ovalWidthRad"] = c.aurora.ovalWidthRad;
    aurora["intensity"] = c.aurora.intensity;
    aurora["electronEnergyKeV"] = c.aurora.electronEnergyKeV;
    aurora["oxygenShare"] = c.aurora.oxygenShare;
    aurora["nitrogenShare"] = c.aurora.nitrogenShare;
    aurora["localIntensity"] = c.aurora.localIntensity;
    celestial["aurora"] = aurora;
    output["celestial"] = celestial;

    const auto& w = frame.waves;
    auto waves = Napi::Object::New(env);
    waves["tideHeight"] = w.tideHeight;
    waves["barometricSurge"] = w.barometricSurge;
    waves["rainIntensity"] = w.rainIntensity;
    waves["springNeap"] = w.springNeap;
    waves["windSpeed"] = w.windSpeed;
    waves["waveEnergy"] = w.waveEnergy;
    waves["significantHeight"] = w.significantHeight;
    waves["time"] = w.time;
    waves["seaLevel"] = w.seaLevel;
    waves["absorption"] = numbers(env, w.absorption);
    waves["scatter"] = numbers(env, w.scatter);
    waves["components"] = project(env, w.components, [](Napi::Env env, const sim::WaveComponent& c) {
        auto obj = Napi::Object::New(env);
        obj["dirX"] = c.dirX;
        obj["dirZ"] = c.dirZ;
        obj["amplitude"] = c.amplitude;
        obj["wavelength"] = c.wavelength;
        obj["speed"] = c.speed;
        obj["steepness"] = c.steepness;
        obj["phase"] = c.phase;
        return obj;
    });
    waves["impulses"] = project(env, w.impulses, [](Napi::Env env, const sim::WaveImpulse& imp) {
        auto obj = Napi::Object::New(env);
        obj["origin"] = numbers(env, std::array{imp.origin.x, imp.origin.y, imp.origin.z});
        obj["startTime"] = imp.startTime;
        obj["amplitude"] = imp.amplitude;
        obj["wavelength"] = imp.wavelength;
        obj["speed"] = imp.speed;
        obj["damping"] = imp.damping;
        obj["kind"] = uint8_t(imp.kind);
        return obj;
    });
    output["waves"] = waves;

    const auto& st = frame.storm;
    auto storm = Napi::Object::New(env);
    storm["kind"] = st.kind;
    storm["intensity"] = st.intensity;
    storm["distance"] = st.distance;
    storm["radiusMax"] = st.radiusMax;
    storm["vorticity"] = st.vorticity;
    storm["dustStorm"] = st.dustStorm;
    storm["lightningRate"] = st.lightningRate;
    storm["hurricaneWind"] = st.hurricaneWind;
    storm["tornadoStrength"] = st.tornadoStrength;
    storm["tornadoPos"] = numbers(env, st.tornadoPos);
    storm["tornadoRadius"] = st.tornadoRadius;
    storm["tornadoTouchdown"] = st.tornadoTouchdown;
    storm["tornadoRopeOut"] = st.tornadoRopeOut;
    output["storm"] = storm;
}

Napi::Object natural(Napi::Env env, const Frame& frame, Napi::Object output) {
    sky(env, frame, output);
    output["flying"] = frame.flying;
    auto far = Napi::Object::New(env);
    far["added"] = Napi::Array::New(env);
    far["removed"] = Napi::Array::New(env);
    output["far"] = far;
    output["cubes"] = farCubes(env, frame);
    if (frame.voxelBox) {
        auto box = Napi::Object::New(env);
        box["min"] = numbers(env, frame.voxelBox->min);
        box["max"] = numbers(env, frame.voxelBox->max);
        output["voxelBox"] = box;
    } else {
        output["voxelBox"] = env.Null();
    }
    output["ground"] = optional(env, frame.ground);
    output["waterLevel"] = optional(env, frame.waterLevel);
    auto ready = Napi::Object::New(env);
    ready["site"] = frame.siteReady;
    ready["local"] = frame.localReady;
    ready["region"] = frame.regionReady;
    ready["far"] = frame.farReady;
    output["ready"] = ready;
    auto tiles = Napi::Object::New(env);
    constexpr std::array names{"region", "local", "site", "ground"};
    for (size_t level = 1; level < frame.tilesWanted.size(); ++level) {
        auto progress = Napi::Object::New(env);
        progress["wanted"] = frame.tilesWanted[level];
        progress["finished"] = frame.tilesFinished[level];
        tiles[names[level - 1]] = progress;
    }
    output["tiles"] = tiles;
    auto pending = Napi::Object::New(env);
    pending["chunks"] = double(frame.pendingChunks);
    pending["patches"] = double(frame.pendingCubes);
    output["pending"] = pending;
    output["generationMs"] = frame.generationMs;
    output["streamingMs"] = frame.streamingMs;
    return output;
}

} // namespace

Napi::Object renderFrame(Napi::Env env, const Frame& frame) {
    auto output = Napi::Object::New(env);
    output["eye"] = numbers(env, frame.eye);
    if (frame.target) {
        auto target = Napi::Object::New(env);
        target["voxel"] = coordinates(env, frame.target->voxel);
        target["material"] = uint8_t(frame.target->material);
        output["target"] = target;
    } else {
        output["target"] = env.Null();
    }
    const auto mesh = [](Napi::Env env, const ChunkMesh& value) {
        auto chunk = chunkMesh(env, value);
        chunk["faces"] = packed(env, value.faces);
        chunk["quads"] = env.Null();
        return chunk;
    };
    output["chunks"] = project(env, frame.chunks, [](Napi::Env env, const ChunkMesh& value) {
        auto chunk = chunkMesh(env, value);
        chunk["faces"] = Napi::Int16Array::New(env, 0);
        chunk["quads"] = quads(env, value.faces);
        return chunk;
    });
    output["waterMeshes"] = project(env, frame.waterMeshes, mesh);
    output["unloaded"] = project(env, frame.unloaded, coordinates);
    output["spawned"] = project(env, frame.spawned, [](Napi::Env env, const DebrisMesh& value) {
        auto body = Napi::Object::New(env);
        body["id"] = value.id;
        body["faces"] = packed(env, value.faces);
        return body;
    });
    output["debris"] = project(env, frame.debris, [](Napi::Env env, const DebrisPose& value) {
        auto body = Napi::Object::New(env);
        body["id"] = value.id;
        body["position"] = numbers(env, value.pose.position);
        body["rotation"] = numbers(env, value.pose.rotation);
        return body;
    });
    output["editedTiles"] = double(frame.editedTiles);
    output["visibleChunks"] = double(frame.visibleChunks);
    output["bodies"] = double(frame.bodies);
    output["nativeMs"] = frame.nativeMs;
    output["particles"] = packed(env, frame.particles);
    output["particleOrigin"] = numbers(env, frame.particleOrigin);
    output["retired"] = numbers(env, frame.retired);
    output["streamingReady"] = frame.streamingReady;
    output["buildStock"] = frame.buildStock;
    output["sandAirborne"] = double(frame.sandAirborne);
    output["sandDeposited"] = double(frame.sandDeposited);
    output["sandEscaped"] = double(frame.sandEscaped);
    output["debrisEscapedKg"] = frame.debrisEscapedKg;
    output["excavatedKg"] = frame.excavatedKg;
    auto water = Napi::Object::New(env);
    water["initial"] = double(frame.water.initial);
    water["bulk"] = double(frame.water.bulk);
    water["airborne"] = double(frame.water.airborne);
    water["escaped"] = double(frame.water.escaped);
    water["infiltrated"] = double(frame.water.infiltrated);
    water["evaporated"] = double(frame.water.evaporated);
    water["stashed"] = double(frame.water.stashed);
    output["water"] = water;
    output["waterDepth"] = optional(env, frame.waterDepth);
    return natural(env, frame, output);
}

} // namespace derivean
