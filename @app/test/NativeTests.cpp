#include "astronomy/constant/Sky.hpp"
#include "calendar/fn/DayTimeClock.hpp"
#include "calendar/type/Clock.hpp"
#include "codec/fn/OpusDecode.hpp"
#include "core/service/Workers.hpp"
#include "cubes/type/CubeBatch.hpp"
#include "game/type/Game.hpp"
#include "input/type/InputState.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/FlowField.hpp"
#include "weather/fn/LavaLight.hpp"
#include "map/service/GlobeRenderer.hpp"
#include "physics/fn/Acoustics.hpp"
#include "resource/fn/AppResources.hpp"
#include "resource/fn/AudioResources.hpp"
#include "resource/fn/Resources.hpp"
#include "runtime/fn/CheckpointCadence.hpp"
#include "runtime/service/CheckpointStore.hpp"
#include "runtime/service/WorldLoader.hpp"
#include "scene/fn/FrameToAcoustics.hpp"
#include "service/AudioEngine.hpp"
#include "sky/fn/SkyLight.hpp"
#include "sky/type/CelestialFX.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/GlobeMesh.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "terrain/fn/Terrain.hpp"
#include "ui/fn/GlobeWeatherSummary.hpp"
#include "ui/fn/InspectFormat.hpp"
#include "ui/fn/WorldInputParse.hpp"
#include "water/fn/WaveHeight.hpp"
#include "weather/type/LightningState.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string_view>
#include <thread>
#include <tuple>

namespace {

int gFailures = 0;

void expect(bool cond, const char* msg) {
    if (!cond) {
        std::fprintf(stderr, "FAIL: %s\n", msg);
        ++gFailures;
    }
}

void testEmbeddedResources() {
    using derivean::render::getResource;
    using derivean::app::getAppResource;

    const char* requiredShaders[] = {
        "shader/sky/Sky.vert", "shader/sky/Sky.frag",
        "shader/sky/Stars.vert", "shader/sky/Stars.frag",
        "shader/sky/Planets.vert", "shader/sky/Planets.frag",
        "shader/sky/Comets.vert", "shader/sky/Comets.frag",
        "shader/sky/Meteors.vert", "shader/sky/Meteors.frag",
        "shader/sky/Aurora.vert", "shader/sky/Aurora.frag",
        "shader/terrain/Cube.vert", "shader/terrain/Cube.frag",
        "shader/terrain/Shadow.vert", "shader/terrain/Shadow.frag",
        "shader/water/Water.vert", "shader/water/Water.frag",
        "shader/clouds/Clouds.vert", "shader/clouds/Clouds.frag",
        "shader/post/Fog.vert", "shader/post/Fog.frag",
        "shader/fx/WeatherFx.vert", "shader/fx/WeatherFx.frag",
        "shader/fx/Lightning.vert", "shader/fx/Lightning.frag",
        "shader/fx/Tornado.frag", "shader/fx/VolcanoPlume.frag",
        "shader/map/Globe.vert", "shader/map/Globe.frag",
        "shader/post/Compose.vert", "shader/post/Compose.frag",
        "shader/ui/RmlUi.vert", "shader/ui/RmlUi.frag",
    };
    for (const char* s : requiredShaders) {
        expect(!getResource(s).empty(), s);
    }

    const auto bsc = getResource("assets/bsc5.bin");
    expect(bsc.size == 72768, "bsc5.bin must hold exact 9,096 8-byte stars (72,768 bytes)");
    expect(getResource("assets/moon.jpg").size > 10000, "moon.jpg embedded");
    expect(getResource("assets/milkyway.webp").size > 1000000, "milkyway.webp embedded");

    expect(getAppResource("fonts/Inter.ttf").size > 10000, "Inter.ttf embedded");
    expect(getAppResource("fonts/JetBrainsMono-Medium.ttf").size > 10000, "JetBrainsMono-Medium.ttf embedded");
    expect(!getAppResource("ui/hud.rml").empty(), "hud.rml embedded");
    expect(!getAppResource("ui/hud.rcss").empty(), "hud.rcss embedded");
}

void testGregorianCalendar() {
    derivean::Frame f{};
    f.calendarEpoch = 2451545.0; // 2000-01-01 12:00 UTC
    f.solarDay = 86400.0;
    f.calendar.seconds = 0.0;
    f.sphere.longitude = 0.0;

    const auto c0 = derivean::app::formatWorldClock(f);
    expect(c0.year == 2000 && c0.month == 1 && c0.day == 1 && c0.hour == 12 && c0.minute == 0,
           "J2000 epoch must format to 2000-01-01 12:00 UTC");

    // 2000 is a 400-year leap year: +59 days from Jan 1 -> Feb 29, 2000!
    f.calendar.seconds = 59.0 * 86400.0;
    const auto cLeap = derivean::app::formatWorldClock(f);
    expect(cLeap.year == 2000 && cLeap.month == 2 && cLeap.day == 29, "2000-02-29 leap day");

    // Date line rollover at +180° (+12h from 2000-01-01 18:00 UTC -> 2000-01-02 06:00 UTC+12).
    f.calendar.seconds = 6.0 * 3600.0; // 18:00 UTC
    f.sphere.longitude = 3.14159265358979323846;
    const auto cDl = derivean::app::formatWorldClock(f);
    expect(cDl.year == 2000 && cDl.month == 1 && cDl.day == 2 && cDl.hour == 6 && cDl.utcOffsetHours == 12,
           "Date line UTC+12 rollover");
}

void testPackAndShiftFaces() {
    derivean::FaceMesh raw = {
        1, 1, 10, 4, 6, 8, 12, 5, 0x3A
    };
    std::vector<derivean::render::PackedFace> packed;
    derivean::render::packEngineFaces(raw, 3, {-100, -50, 200}, 128, packed);
    expect(packed.size() == 1, "one packed face emitted");
    const auto& f = packed[0];
    expect(((f.w3 >> 3) & 15u) == 3u, "level preserved");
    expect(((f.w3 >> 7) & 255u) == 128u, "rise preserved");
    expect(((f.w2 >> 16) & 255u) == 5u, "material preserved");
    expect(((f.w2 >> 24) & 255u) == 0x3Au, "occlusion preserved");

    // Shift by (+10, +20, -30) and verify signed plane/lowU/lowV update accurately (axis=1: plane=y, lowU=z, lowV=x).
    derivean::render::shiftPackedFaces(packed, {10, 20, -30});
    auto sext = [](uint32_t v) -> int32_t { return (v & 0x8000u) ? int32_t(v | 0xFFFF0000u) : int32_t(v & 0xFFFFu); };
    expect(sext(packed[0].w0 & 0xFFFFu) == (10 - 50 + 20), "shifted Y plane");
    expect(sext((packed[0].w0 >> 16) & 0xFFFFu) == (4 + 200 - 30), "shifted Z lowU");
    expect(sext(packed[0].w1 & 0xFFFFu) == (6 - 100 + 10), "shifted X lowV");

    const auto fraction = derivean::coverFace(12, 15);
    raw = {0, -1, 10, 4, 6, 1, 1, 5, int16_t(fraction | 0x3A)};
    packed.clear();
    derivean::render::packEngineFaces(raw, 0, {}, 0, packed);
    expect(((packed[0].w3 >> 18) & 255u) == (fraction >> 8), "cover lip keeps the two sixteenth-height fields");
    expect(((packed[0].w2 >> 24) & 255u) == 0x3Au, "cover height leaves corner occlusion intact");

    const auto melt = derivean::material::moltenMaterial(derivean::Material::Peridotite);
    raw = {1, 1, 1, 0, 0, 1, 1, int16_t(melt), 0};
    packed.clear();
    derivean::render::packEngineFaces(raw, 0, {}, 0, packed);
    expect(((packed[0].w2 >> 16) & 255u) == uint8_t(melt), "packed terrain retains molten phase and lithology");
}

void testGlobeRaycast() {
    derivean::render::GlobeView view{0.0f, 0.0f, 3.0f};
    const auto center = derivean::render::GlobeRenderer::raycast(0.5f, 0.5f, 16.0f / 9.0f, view);
    expect(center.has_value(), "center ray hits globe");
    if (center) {
        expect(std::abs(center->x - 1.0) < 1e-4 && std::abs(center->y) < 1e-4 && std::abs(center->z) < 1e-4,
               "center hit at yaw=0 pitch=0 lands on (+1, 0, 0)");
    }
    const auto miss = derivean::render::GlobeRenderer::raycast(0.02f, 0.02f, 16.0f / 9.0f, view);
    expect(!miss.has_value(), "corner space click misses globe");

    // Flat 2:1 equirectangular strip map raycast & projection round-trip (including antimeridian wrap).
    derivean::render::GlobeView flatView{};
    flatView.flatMap = true;
    flatView.flatCenterLon = 0.0f;
    flatView.flatCenterLat = 0.0f;
    flatView.flatZoom = 1.0f;
    const auto flatCenter = derivean::render::GlobeRenderer::raycast(0.5f, 0.5f, 16.0f / 9.0f, flatView);
    expect(flatCenter.has_value() && std::abs(flatCenter->x - 1.0) < 1e-4
           && std::abs(flatCenter->y) < 1e-4 && std::abs(flatCenter->z) < 1e-4,
           "flat map center at lon=0 lat=0 hits (+1, 0, 0)");
    const auto flatMarginMiss = derivean::render::GlobeRenderer::raycast(0.5f, 0.01f, 16.0f / 9.0f, flatView);
    expect(!flatMarginMiss.has_value(), "flat map top margin outside [-90, +90] returns miss");

    // Round-trip projection <-> raycast across eastern and western hemispheres with non-zero pan & zoom.
    flatView.flatCenterLon = 2.6f; // near antimeridian
    flatView.flatCenterLat = 0.25f;
    flatView.flatZoom = 2.0f;
    const derivean::geometry::Vec3 wrapDir{std::cos(0.3) * std::cos(-3.0), std::cos(0.3) * std::sin(-3.0), std::sin(0.3)};
    const auto flatProj = derivean::render::GlobeRenderer::project(wrapDir, 16.0f / 9.0f, flatView);
    expect(flatProj.visible, "antimeridian point projects visibly when flat map pans near +150E");
    const auto flatBack = derivean::render::GlobeRenderer::raycast(flatProj.normX, flatProj.normY, 16.0f / 9.0f, flatView);
    expect(flatBack.has_value()
           && std::abs(flatBack->x - wrapDir.x) < 1e-3
           && std::abs(flatBack->y - wrapDir.y) < 1e-3
           && std::abs(flatBack->z - wrapDir.z) < 1e-3,
           "flat map project() and raycast() round-trip cleanly across the antimeridian");
}

void testPolarParallelTransport() {
    // Rotating the tangent ENU basis by +90° around +Up must preserve the exact ECEF forward vector (DREV-034).
    const derivean::Position e0{1.0, 0.0, 0.0};
    const derivean::Position s0{0.0, 1.0, 0.0};
    const derivean::Position e1{0.0, 1.0, 0.0};
    const derivean::Position s1{-1.0, 0.0, 0.0};
    const float y = derivean::app::reprojectYaw(0.35f, e0, s0, e1, s1);
    const double fx0 = -std::sin(0.35) * e0[0] - std::cos(0.35) * s0[0];
    const double fy0 = -std::sin(0.35) * e0[1] - std::cos(0.35) * s0[1];
    const double fx1 = -std::sin(double(y)) * e1[0] - std::cos(double(y)) * s1[0];
    const double fy1 = -std::sin(double(y)) * e1[1] - std::cos(double(y)) * s1[1];
    expect(std::abs(fx0 - fx1) < 1e-4 && std::abs(fy0 - fy1) < 1e-4,
           "reprojectYaw preserves ECEF forward across 90 deg basis rotation");
}

void testAudioResourcesAndCodec() {
    using namespace derivean::audio;
    expect(embeddedAudioCount() == SoundCount, "all 47 CC0/PD Opus assets must be embedded");
    for (size_t i = 0; i < SoundCount; ++i) {
        const auto view = getAudioResource(SoundResourceKeys[i]);
        expect(!view.empty() && view.size > 1500, SoundResourceKeys[i].data());
    }
    SampleBank bank{};
    expect(loadEmbeddedSampleBank(bank), "all 47 embedded Opus streams decode cleanly");
    expect(bank.loadedCount == SoundCount, "SampleBank loadedCount matches SoundCount");
    for (size_t i = 0; i < SoundCount; ++i) {
        const auto& clip = bank.clips[i];
        expect(clip.sampleRate == 48000, "decoded Opus sample rate is 48 kHz");
        expect(clip.durationSec() > 0.25, "decoded Opus clip has valid non-zero duration");
    }
}

void testAcousticPhysics() {
    using namespace derivean::audio;
    // Speed of sound at 20 °C, 50% RH is ~343.5 m/s (Cramer 1993).
    const double c20 = speedOfSound(20.0, 0.5);
    expect(c20 > 342.5 && c20 < 344.5, "speedOfSound(20C, 50% RH) near 343.5 m/s");
    expect(speedOfSound(-20.0, 0.2) < c20, "colder air has lower speed of sound");

    // Exact ISO 9613-1 air absorption cutoff decreases with distance and drier air.
    const float fcNear = airAbsorptionCutoffHz(100.0, 0.5, 20.0, 101325.0);
    const float fcFar = airAbsorptionCutoffHz(3000.0, 0.5, 20.0, 101325.0);
    const float fcDry = airAbsorptionCutoffHz(3000.0, 0.1, 20.0, 101325.0);
    expect(fcNear > fcFar && fcFar > 200.0f, "distant thunder loses high frequencies via ISO 9613-1");
    expect(fcDry < fcFar, "drier air absorbs treble more strongly");

    // Maekawa (1968) barrier diffraction shadows high frequencies behind a cliff while preserving low rumble.
    const float barOpen = maekawaBarrierCutoffHz(0.0, 343.0);
    const float barCliff = maekawaBarrierCutoffHz(4.0, 343.0);
    expect(barOpen > 18000.0f && barCliff < 500.0f && maekawaBarrierGain(4.0, 343.0) < 0.7f,
           "Maekawa diffraction shadows treble behind intervening terrain barrier");

    // Brown & Duda (1998) binaural head-shadow + Woodworth ITD: source on right delivers earlier & brighter right-ear impulse.
    BinauralHead head{};
    head.configure(1.2f, 48000.0f, 1.0f, 343.0f, true);
    float energyL = 0.0f, energyR = 0.0f;
    for (int i = 0; i < 64; ++i) {
        float l = 0.0f, r = 0.0f;
        head.processMonoAdd(i == 0 ? 1.0f : 0.0f, 1.0f, l, r);
        energyL += l * l;
        energyR += r * r;
    }
    expect(energyR > energyL * 1.4f, "Brown & Duda head-shadow delivers brighter energy to ipsilateral right ear");

    // ENU spatial panning matches Camera.cpp: yaw=0 faces -Z (North), so +X (East) is right ear;
    // yaw=+pi/2 faces -X (West), so -Z (North) is right ear!
    const StereoPan eastPan = spatialPan({0, 0, 0}, 0.0f, {500, 0, 0});
    expect(eastPan.right > eastPan.left * 2.0f, "source to East pans right when facing North (yaw=0)");
    const StereoPan westPan = spatialPan({0, 0, 0}, 0.0f, {-500, 0, 0});
    expect(westPan.left > westPan.right * 2.0f, "source to West pans left when facing North (yaw=0)");
    const StereoPan northWhenWest = spatialPan({0, 0, 0}, 1.5707963f, {0, 0, -500});
    expect(northWhenWest.right > northWhenWest.left * 2.0f, "source to North pans right when facing West (yaw=+pi/2)");
}

void testAudioEngineSynthesis() {
    using namespace derivean::audio;
    AudioEngine engine;
    expect(engine.init(false), "headless AudioEngine init loads embedded sample bank");

    // Build a coastal storm frame with rain, waves, wind, and a close lightning strike.
    derivean::Frame f{};
    f.eye = {0.0, 2.0, 0.0};
    f.ground = 0.2;
    f.waterLevel = 0.0;
    f.waves.seaLevel = 0.0;
    f.waves.significantHeight = 2.4;
    f.weather.temperature = 20.0;
    f.weather.humidity = 0.7;
    f.weather.rain = 12.0;
    f.weather.windX = 14.0;
    f.storm.lightningRate = 0.0;

    const ListenerPose pose{f.eye, 0.0f, 0.0f};
    const AcousticSnapshot snap = interpretFrame(f, pose, 0.85f, false, false);
    expect(snap.oceanWavesGain > 0.05f && snap.oceanCliffGain > 0.05f, "coastal storm drives surf & cliff layers");
    expect(snap.rainHeavyGain > 0.2f, "heavy rain (12 mm/h) drives heavy downpour bed");
    expect(!snap.underwater && snap.surfaceLowpassHz > 18000.0f, "above water keeps full bandwidth");

    // Standing on dry beach 4 m from ocean (waterLevel == nullopt, oceanDistance = 4 m, sea to East)
    // must STILL hear smooth ocean surf panned right toward the sea!
    derivean::Frame beachFrame = f;
    beachFrame.waterLevel = std::nullopt;
    beachFrame.acoustics.oceanDistance = 4.0;
    beachFrame.acoustics.oceanDirX = 1.0;
    beachFrame.acoustics.oceanDirZ = 0.0;
    beachFrame.weather.rain = 0.8; // light drizzle
    const AcousticSnapshot beachSnap = interpretFrame(beachFrame, pose, 0.85f, false, false);
    expect(beachSnap.oceanWavesGain + beachSnap.oceanBeachGain + beachSnap.oceanCliffGain > 0.25f,
           "standing on dry beach near ocean continuously hears surf");
    expect(beachSnap.oceanAzimuthRad > 0.5f && beachSnap.oceanBinauralWidth > 0.1f,
           "ocean surf steers binaurally toward sea on the East");
    expect(beachSnap.rainLightGain > 0.10f && beachSnap.rainHeavyGain == 0.0f,
           "light drizzle (0.8 mm/h) plays gentle rain_light without heavy downpour");
    expect(beachSnap.reverbWet == 0.0f && beachSnap.waterDropsGain == 0.0f,
           "open beach stays dry with zero overhang drips");

    // Deep rocky granite cave vs snow-blanketed cave (Delany-Bazley 1970 winter snow hush):
    derivean::Frame canyonFrame = f;
    canyonFrame.acoustics.canyonEnclosure = 0.85;
    canyonFrame.acoustics.wallDistance = 8.0;
    canyonFrame.acoustics.overheadShelter = 0.96;
    canyonFrame.acoustics.groundAbsorption = 0.05; // bare granite
    const AcousticSnapshot canyonSnap = interpretFrame(canyonFrame, pose, 0.85f, false, false);
    expect(canyonSnap.reverbWet > 0.20f && canyonSnap.procEnclosure01 > 0.8f,
           "canyon enclosure engages rocky reflections and canyon wind resonance");
    expect(canyonSnap.windPitch < snap.windPitch, "canyon deepens wind pitch compared to open plain");
    expect(canyonSnap.rainCutoffHz < 2200.0f && canyonSnap.waterDropsGain > 0.04f && canyonSnap.dripBubbleRate > 0.25f,
           "deep cave roof muffles direct rain and introduces subtle Minnaert lip dripping");

    derivean::Frame snowCanyon = canyonFrame;
    snowCanyon.weather.snowpack = 40.0; // deep fresh snowpack
    const AcousticSnapshot snowSnap = interpretFrame(snowCanyon, pose, 0.85f, false, false);
    expect(snowSnap.reverbWet < canyonSnap.reverbWet * 0.6f && snowSnap.reverbDamp > canyonSnap.reverbDamp,
           "Delany-Bazley deep snowpack damps and hushes canyon reflections");

    // Ocean diving during rain engages BOTH underwater LPF/hydrophone AND Nystuen (1986) 14-15 kHz underwater rain!
    derivean::Frame oceanDive = f;
    oceanDive.eye = {0.0, -0.5, 0.0};
    const AcousticSnapshot diveSnap = interpretFrame(oceanDive, {oceanDive.eye, 0.0f, 0.0f}, 0.85f, false, false);
    expect(diveSnap.underwater && diveSnap.surfaceLowpassHz < 600.0f && diveSnap.underwaterGain > 0.2f
           && diveSnap.underwaterRainGain > 0.2f,
           "ocean diving in rain engages underwater LPF, hydrophone bed, and Nystuen 14 kHz rain shimmer");

    // Ankle-deep wading (feet-based waterDepth=0.25m, ears 1.5m above water) must NOT muffle audio.
    derivean::Frame wadeFrame = f;
    wadeFrame.waterLevel = std::nullopt;
    wadeFrame.waterDepth = 0.25f;
    const AcousticSnapshot wadeSnap = interpretFrame(wadeFrame, pose, 0.85f, false, false);
    expect(!wadeSnap.underwater && wadeSnap.surfaceLowpassHz > 18000.0f,
           "ankle-deep wading must not trigger underwater muffling");

    // Dry inland lowland (no local waterLevel or foam) must NOT play ocean surf; alpine stream at 2400 m MUST play.
    derivean::Frame dryInland{};
    dryInland.eye = {0.0, 12.0, 0.0};
    dryInland.ground = 10.0;
    dryInland.waves.seaLevel = 0.0;
    dryInland.waves.significantHeight = 2.0;
    const AcousticSnapshot drySnap = interpretFrame(dryInland, {dryInland.eye, 0.0f, 0.0f}, 0.85f, false, false);
    expect(drySnap.oceanWavesGain == 0.0f && drySnap.oceanBeachGain == 0.0f,
           "dry inland lowland does not play ocean surf");
    derivean::Frame alpine = dryInland;
    alpine.eye = {0.0, 2400.0, 0.0};
    alpine.ground = 2398.0;
    alpine.water.airborne = 60;
    const AcousticSnapshot alpineSnap = interpretFrame(alpine, {alpine.eye, 0.0f, 0.0f}, 0.85f, false, false);
    expect(alpineSnap.streamGain > 0.05f, "alpine stream plays above 320 m elevation");

    // Physical 3D multi-segment traveling thunder arrival delay along a slanted bolt (base at 343.5 m ~ 1.0 s).
    engine.update(&f, pose, 0.016f, false);
    engine.triggerLightning({{343.5, 0.0, 0.0}, {1000.0, 2400.0, 400.0}, 1.0f, false, 0x42u});
    const uint32_t initialSegs = engine.stats().pendingThunders;
    expect(initialSegs >= 3, "slanted 3D lightning bolt schedules >= 3 traveling thunder segments");
    for (int i = 0; i < 3; ++i) engine.update(&f, pose, 0.2f, false); // 0.6 s elapsed
    expect(engine.stats().pendingThunders == initialSegs, "all thunder segments still in flight at t=0.6s");
    for (int i = 0; i < 3; ++i) engine.update(&f, pose, 0.2f, false); // 1.2 s elapsed
    expect(engine.stats().pendingThunders < initialSegs && engine.stats().pendingThunders >= 1,
           "nearest thunder segment arrived after ~1.0s while upper cloud segments continue traveling");

    // Recenter / resetWorld clears stale world-space pending thunders.
    derivean::Frame recentered = f;
    recentered.sphere.recentered = true;
    engine.update(&recentered, pose, 0.016f, false);
    expect(engine.stats().pendingThunders == 0, "recenter clears stale pending thunders");

    // Render ~250 ms of stereo audio across blocks (allows organic 550 ms environmental fade-in)
    // and verify finite, bounded, audible output.
    std::vector<float> pcm(512 * 2, 0.0f);
    float peak = 0.0f;
    bool allFinite = true;
    for (int blk = 0; blk < 24; ++blk) {
        engine.renderBlock(pcm.data(), 512);
        for (float v : pcm) {
            if (!std::isfinite(v)) allFinite = false;
            peak = std::max(peak, std::abs(v));
        }
    }
    expect(allFinite, "AudioEngine rendered PCM is 100% finite (zero NaN/Inf)");
    expect(peak > 0.01f && peak <= 1.0f, "AudioEngine renders audible bounded stereo signal");
    engine.resetWorld();
    engine.destroy();
}

void testCelestialFx() {
    using namespace derivean::render;

    derivean::CelestialFrame c{};
    for (uint8_t i = 0; i < 7; ++i) {
        c.planets[i] = {i, {0.3, 0.7 + 0.03 * i, 0.5}, {0.3, 0.7, 0.5}, -4.2 + 1.4 * i, 0.82};
    }
    std::array<PlanetGpuData, MaxPlanetsGpu> pOut{};
    const uint32_t pCount = packPlanets(c, pOut);
    expect(pCount == 7, "packPlanets packs all 7 major planets");
    expect(pOut[0].colorAndSize.r > pOut[6].colorAndSize.r, "bright Venus has higher flux than faint Neptune");

    c.comets.push_back({1, {0.2, 0.6, 0.7}, {-0.3, 0.8, 0.5}, {-0.1, 0.7, 0.6}, 1.5, 0.12});
    c.comets.push_back({2, {0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, 2.0, 0.10}); // exact opposition
    c.comets.push_back({3, {0.2, 0.6, 0.7}, {-0.3, 0.8, 0.5}, {-0.1, 0.7, 0.6}, 11.5, 0.10}); // too faint (>9 mag)
    std::array<CometRibbonGpuData, MaxCometRibbonsGpu> cOut{};
    const uint32_t cCount = packComets(c, cOut);
    expect(cCount == 4, "normal comet packs 3 ribbons (circular coma + tangent ion/dust tails); opposition comet keeps circular coma");
    expect(cOut[0].originAndLen.w == 0.0f && cOut[1].originAndLen.w > 0.0f && cOut[3].originAndLen.w == 0.0f,
           "coma uses circular billboard sentinel (len == 0) while tails project onto tangent plane");

    c.earthApex = {0.0, 0.9, 0.43};
    c.showers.push_back({1, {0.0, 0.9, 0.43}, 36000.0, 59.0, 2.2}); // high ZHR to trigger deterministically
    MeteorFieldState mState{};
    std::array<MeteorStreakGpuData, MaxMeteorsGpu> mOut{};
    std::optional<TransientSkyLight> fireball;
    uint32_t spawnedDay = stepMeteors(mState, c, 0.9f, 0.05f, mOut, fireball);
    expect(spawnedDay == 0 && mState.active.empty(), "bright daylight suppresses meteor spawns");

    uint32_t totalVisible = 0;
    for (int step = 0; step < 8; ++step) {
        totalVisible += stepMeteors(mState, c, 0.002f, 0.05f, mOut, fireball);
    }
    expect(totalVisible > 0, "dark-sky IMO meteor shower spawns visible streaks");

    // Inject a bright bolide (mag -8.0) and verify unified transient sky light emission.
    mState.active.push_back({{0.0f, 0.9f, 0.43f}, {0.3f, 0.7f, 0.64f}, 0.15f, 0.4f, -8.0f, {0.78f, 1.0f, 0.88f}});
    stepMeteors(mState, c, 0.002f, 0.05f, mOut, fireball);
    expect(fireball.has_value() && fireball->strength > 0.01f, "mag -8 bolide emits unified TransientSkyLight");
}

void testStormLightningFx() {
    using namespace derivean::render;

    derivean::LightningBolt groundBolt{{500.0, 100.0, 200.0}, {750.0, 2900.0, 350.0}, 1.2f, false, 0xCAFEBABEu};
    std::vector<BoltSegmentWorld> segsA, segsB;
    buildFractalBolt(groundBolt, segsA, MaxLightningSegmentsGpu / 2u);
    buildFractalBolt(groundBolt, segsB, MaxLightningSegmentsGpu / 2u);
    expect(segsA.size() >= 16 && segsA.size() == segsB.size(),
           "fractal bolt builds deterministic branched Lichtenberg geometry");

    // Cloud-to-ground strike emits 3D segments, localized cloudFlashPos, fogFlash, and groundFlash.
    LightningFieldState st{};
    derivean::Frame f{};
    f.eye = {0.0, 100.0, 0.0};
    f.lightningBolts.push_back(groundBolt);
    const auto out = stepLightning(st, f, {0.0, 0.0, 0.0}, 0.025f);
    expect(out.segmentCount == segsA.size(), "ground bolt projects all fractal segments");
    expect(out.cloudFlashPos.w > 0.2f, "ground bolt feeds volumetric cloudFlashPos");
    expect(out.fogFlash > 0.1f, "ground bolt drives valley fogFlash");
    expect(out.groundFlash.has_value() && out.groundFlash->strength > 0.1f,
           "close ground bolt emits localized TransientSkyLight");

    // Verify applyTransientSkyLight illuminates ambient without perturbing skyLuminance, and is a no-op in plain mode.
    SkyUniforms u{};
    u.skyAmbientAndSea = glm::vec4(0.05f, 0.05f, 0.06f, 0.0f);
    u.skyAntiAndBright = glm::vec4(0.04f, 0.04f, 0.05f, 0.01f);
    applyTransientSkyLight(u, *out.groundFlash);
    expect(u.skyAmbientAndSea.b > 0.15f && std::abs(u.skyAntiAndBright.w - 0.01f) < 1e-6f,
           "transient light boosts terrain hemisphere irradiance while preserving skyLuminance");
    SkyUniforms uPlain{};
    uPlain.skyAmbientAndSea = glm::vec4(0.05f, 0.05f, 0.06f, 0.0f);
    uPlain.sunDiscAndPlain.w = 1.0f;
    applyTransientSkyLight(uPlain, *out.groundFlash);
    expect(std::abs(uPlain.skyAmbientAndSea.b - 0.06f) < 1e-6f, "plain mode ignores transient sky light");

    // Shifting renderOrigin mid-bolt re-projects segments and cloudFlashPos accurately by exact -deltaOrigin.
    derivean::Frame emptyF{};
    emptyF.eye = {0.0, 100.0, 0.0};
    const auto shiftedOut = stepLightning(st, emptyF, {128.0, -64.0, 256.0}, 0.016f);
    expect(shiftedOut.segmentCount == out.segmentCount, "mid-bolt renderOrigin shift preserves all segments");
    expect(std::abs((shiftedOut.segments[0].aAndWidth.x - out.segments[0].aAndWidth.x) + 128.0f) < 1e-3f &&
           std::abs((shiftedOut.cloudFlashPos.z - out.cloudFlashPos.z) + 256.0f) < 1e-3f,
           "mid-bolt renderOrigin shift updates segment & cloudFlashPos render coordinates cleanly");

    // Sheet-only intra-cloud bolt lights clouds but produces zero ground segments and zero groundFlash.
    LightningFieldState sheetSt{};
    derivean::Frame sheetF{};
    sheetF.eye = {0.0, 100.0, 0.0};
    sheetF.lightningBolts.push_back({{400.0, 1800.0, 200.0}, {900.0, 3100.0, 500.0}, 1.0f, true, 0x1234u});
    const auto sheetOut = stepLightning(sheetSt, sheetF, {0.0, 0.0, 0.0}, 0.025f);
    expect(sheetOut.segmentCount == 0 && !sheetOut.groundFlash.has_value() && sheetOut.cloudFlashPos.w > 0.2f,
           "sheetOnly flash illuminates clouds without ground bolt or ground flash");

    // Recenter clears stale active bolts cleanly.
    derivean::Frame recF{};
    recF.sphere.recentered = true;
    const auto recOut = stepLightning(st, recF, {0.0, 0.0, 0.0}, 0.016f);
    expect(recOut.segmentCount == 0 && st.bolts.empty(), "recenter clears stale 3D lightning bolts");
}

void testInspectorAndEpochs() {
    using namespace derivean::app;
    expect(formatEpochLabel(5.0e6) == "5.0 Myr"
           && formatEpochLabel(45.1e6) == "45.1 Myr"
           && formatEpochLabel(250.0e6) == "250 Myr",
           "Myr ages format with 0.1 Myr precision under 100 Myr and integer Myr at >= 100 Myr");
    expect(formatEpochLabel(4.6e9) == "4.60 Gyr", "Present Earth age formats in Gyr");
    expect(formatEpochLabel(25000.0) == "25 kyr", "kyr age formats cleanly");
    expect(formatEpochLabel(0.0) == "0 yr" && formatEpochLabel(-100.0) == "0 yr", "zero/negative age clamps cleanly");
    expect(formatEpochLabel(std::nan("")) == "4.60 Gyr", "NaN age falls back to 4.60 Gyr");
    const auto seed42 = parseSeedInput("42");
    const auto seed007 = parseSeedInput("  007  ");
    const auto seed0 = parseSeedInput("0");
    const auto seedEmpty = parseSeedInput("   ");
    const auto seedEarth1 = parseSeedInput("earth");
    const auto seedEarth2 = parseSeedInput("earth");
    const auto seedMars = parseSeedInput("mars");
    expect(seed42.ok && seed42.seed == 42ULL
           && seed007.ok && seed007.seed == 7ULL
           && seed0.ok && seed0.seed == 1ULL,
           "parseSeedInput parses numeric seeds and maps 0 to 1");
    expect(!seedEmpty.ok && seedEmpty.error == SeedParseError::Empty && !seedEmpty.message.empty()
           && seedEarth1.ok && seedEarth2.ok && seedEarth1.seed == seedEarth2.seed
           && seedMars.ok && seedEarth1.seed != seedMars.seed,
           "parseSeedInput rejects empty input with an error and hashes text seeds deterministically");

    auto ageOk = [](std::string_view s, double wantYears) {
        const auto r = parseAgeYearsInput(s);
        return r.ok && r.error == AgeParseError::None && std::abs(r.ageYears - wantYears) < 1.0;
    };
    auto ageErr = [](std::string_view s, AgeParseError wantErr) {
        const auto r = parseAgeYearsInput(s);
        return !r.ok && r.error == wantErr && !r.message.empty();
    };
    expect(ageOk("4.6", 4.6e9)
           && ageOk("4,6 Gyr", 4.6e9)
           && ageOk("5 Myr", 5.0e6)
           && ageOk("80m", 80.0e6)
           && ageOk("500 kyr", 5.0e5)
           && ageOk("0", 0.0)
           && ageOk("0 yr", 0.0)
           && ageOk("8 Gyr", 8.0e9)
           && ageOk("12.2 Gyr", kMaxWorldAgeYears)
           && ageOk("4.6e9 yr", 4.6e9),
           "parseAgeYearsInput accepts valid Gyr/Myr/kyr/yr, single decimal comma, and 0..12.2 Gyr bounds");
    expect(ageErr("", AgeParseError::Empty)
           && ageErr("   ", AgeParseError::Empty)
           && ageErr("500 Myr foo", AgeParseError::TrailingTokens)
           && ageErr("4.6 Gyr extra", AgeParseError::TrailingTokens)
           && ageErr("500 foo", AgeParseError::InvalidUnit)
           && ageErr("1,000,000 yr", AgeParseError::InvalidNumber)
           && ageErr("1,000.5", AgeParseError::InvalidNumber)
           && ageErr("1.2.3 Gyr", AgeParseError::InvalidNumber)
           && ageErr("bad", AgeParseError::InvalidNumber)
           && ageErr("NaN", AgeParseError::InvalidNumber)
           && ageErr("inf", AgeParseError::InvalidNumber)
           && ageErr("0x10", AgeParseError::InvalidNumber)
           && ageErr("-5 Myr", AgeParseError::Negative)
           && ageErr("-0", AgeParseError::Negative)
           && ageErr("20 Gyr", AgeParseError::OutOfRange)
           && ageErr("12.21 Gyr", AgeParseError::OutOfRange),
           "parseAgeYearsInput rejects empty, trailing garbage, unknown units, malformed/negative/out-of-range inputs");
    expect(escapeRml("A & B <C>") == "A &amp; B &lt;C&gt;", "escapeRml sanitizes RML special characters");
    expect(formatInspectionRml({}) == "No site data.", "empty inspection returns clean fallback message");

    derivean::Inspection rec;
    rec.emplace_back("latitude °", 48.25);
    rec.emplace_back("longitude °", -122.75);
    rec.emplace_back("ground", 120.5);
    rec.emplace_back("rock", 118.0);
    rec.emplace_back("seaLevel", 0.0);
    rec.emplace_back("bedrock", std::string("craton"));
    rec.emplace_back("surface", std::string("Sand & <Gravel>"));
    rec.emplace_back("geotherm °C/km", 24.5);
    rec.emplace_back("digFloor m", 14200.0);
    rec.emplace_back("Tectonic speed cm/yr", 4.2);
    rec.emplace_back("Tectonic regime", std::string("ridge / rift"));
    rec.emplace_back("Mantle anomaly K", 85.0);
    rec.emplace_back("Magma fraction", 0.0);
    rec.emplace_back("Day length h", 24.0);
    rec.emplace_back("Weather / Air temperature °C", 16.4);
    rec.emplace_back("Weather / Pressure Pa", 101325.0);
    rec.emplace_back("Weather / Relative humidity", 0.68);
    rec.emplace_back("Weather / Rain mm/h", 2.4);
    rec.emplace_back("Weather / Snow mm/h", 0.0);
    rec.emplace_back("Weather / Wind east m/s", 3.0);
    rec.emplace_back("Weather / Wind south m/s", 4.0);
    rec.emplace_back("Weather / Cloud cover", 0.55);
    rec.emplace_back("Ocean / Current speed m/s", 0.62);
    rec.emplace_back("Ocean / Sea surface temp °C", 19.3);
    rec.emplace_back("Ocean / Upwelling m/day", 0.45);
    rec.emplace_back("Ocean / Salinity kg/m³", 35.4);
    rec.emplace_back("Ocean / Sea ice fraction", 0.42);
    rec.emplace_back("Seismic / Active quakes", 2.0);
    rec.emplace_back("Seismic / Nearest quake km", 320.0);
    rec.emplace_back("Seismic / Nearest quake Mw", 7.4);
    rec.emplace_back("Volcanic / Active eruptions", 1.0);
    rec.emplace_back("Volcanic / Nearest eruption km", 810.0);
    rec.emplace_back("Volcanic / Nearest eruption VEI", 4.0);
    rec.emplace_back("Solar irradiance W/m²", 640.0);
    rec.emplace_back("Gravity m/s²", 9.81);

    const std::string rml = formatInspectionRml(rec);
    expect(rml.find("TERRAIN &amp; LITHOLOGY") != std::string::npos
           && rml.find("OCEAN CIRCULATION") != std::string::npos
           && rml.find("Sand &amp; &lt;Gravel&gt;") != std::string::npos
           && rml.find("0.62 m/s") != std::string::npos
           && rml.find("19.3°C") != std::string::npos
           && rml.find("Ice: 42%") != std::string::npos
           && rml.find("Quakes: 2 (M7.4 @ 320 km)") != std::string::npos
           && rml.find("Volc: 1 (VEI 4 @ 810 km)") != std::string::npos
           && rml.find("35.4 kg/m³") != std::string::npos
           && rml.find("5.0 m/s") != std::string::npos,
           "formatInspectionRml escapes values and includes geology, ocean, sea ice, seismic/volcanic, and atmosphere metrics");

    // Verify Shift+I toggles in-field HUD inspector, M opens Player Map (no analysis tools),
    // I opens Planet Inspector (with analysis tools), and P toggles flat 2:1 map projection.
    InputState in{};
    SDL_Event ev{};
    ev.type = SDL_EVENT_KEY_DOWN;
    ev.key.key = SDLK_I;
    ev.key.mod = SDL_KMOD_LSHIFT;
    handleInputEvent(in, ev, nullptr);
    expect(in.showInspect && !in.globeOpen, "pressing Shift+I toggles Field Inspector HUD on");
    handleInputEvent(in, ev, nullptr);
    expect(!in.showInspect, "pressing Shift+I again toggles Field Inspector HUD off");
    in.menuOpen = true;
    handleInputEvent(in, ev, nullptr);
    expect(!in.showInspect, "pressing Shift+I while menu is open does not toggle Field Inspector");
    in.menuOpen = false;

    // M opens Player Map mode; analytical keys (1-8, T, F, V) are ignored, while P/G/R/C work.
    ev.key.mod = 0;
    ev.key.key = SDLK_M;
    handleInputEvent(in, ev, nullptr);
    expect(in.globeOpen && in.globeMode == GlobeMode::Player, "pressing M opens Player Map mode");
    ev.key.key = SDLK_8;
    handleInputEvent(in, ev, nullptr);
    expect(in.globeView.lens == 0, "analytical lens hotkeys (1-8) are ignored in Player Map mode");
    ev.key.key = SDLK_V;
    handleInputEvent(in, ev, nullptr);
    expect(!in.globeVolcanoes, "V volcano forecast hotkey is ignored in Player Map mode");
    ev.key.key = SDLK_P;
    handleInputEvent(in, ev, nullptr);
    expect(in.globeView.flatMap, "pressing P toggles flat 2:1 strip map in Player Map mode");

    // I switches Player Map -> Planet Inspector without closing, enabling analysis hotkeys.
    ev.key.key = SDLK_I;
    handleInputEvent(in, ev, nullptr);
    expect(in.globeOpen && in.globeMode == GlobeMode::Inspector, "pressing I switches Player Map to Planet Inspector");
    ev.key.mod = SDL_KMOD_LSHIFT;
    handleInputEvent(in, ev, nullptr);
    expect(!in.showInspect, "pressing Shift+I while globe is open does not toggle Field Inspector");
    ev.key.mod = 0;
    ev.key.key = SDLK_8;
    handleInputEvent(in, ev, nullptr);
    expect(in.globeView.lens == 7, "pressing 8 in Planet Inspector selects Ocean / Ice lens #8 (index 7)");
    ev.key.key = SDLK_V;
    handleInputEvent(in, ev, nullptr);
    expect(in.globeVolcanoes, "pressing V in Planet Inspector opens volcanic forecasts");
    ev.key.key = SDLK_P;
    handleInputEvent(in, ev, nullptr);
    expect(!in.globeView.flatMap, "pressing P toggles back to 3D Globe in Planet Inspector");
    ev.key.key = SDLK_I;
    handleInputEvent(in, ev, nullptr);
    expect(!in.globeOpen, "pressing I while already in Planet Inspector closes the globe");
    in.globeOpen = true;
    in.globeMode = GlobeMode::Inspector;
    in.timeRate = 0.0;
    in.queuedCalendarTarget = 425123.125;
    const auto jump = buildEngineCommand(in, 0.016, false);
    const auto afterJump = buildEngineCommand(in, 0.016, false);
    expect(!jump.active && jump.calendarTarget == 425123.125 && jump.timeRate == 0.0 && !afterJump.calendarTarget,
           "the globe dispatches the exact volcanic onset once with the play clock paused");

    // Verify active Earthquake & Volcanic Eruption markers surface as severe EQ / VOLC pins on the 3D globe.
    derivean::GlobalWeatherMap emptyWx{};
    derivean::planet::World mockWorld{};
    derivean::seismology::GeoEvent eq{};
    eq.id = 1;
    eq.kind = derivean::seismology::GeoEventKind::Earthquake;
    eq.unitDir = {1.0, 0.0, 0.0};
    eq.magnitude = 7.6;
    eq.submarine = true;
    derivean::seismology::GeoEvent volc{};
    volc.id = 2;
    volc.kind = derivean::seismology::GeoEventKind::Eruption;
    volc.unitDir = {0.0, 1.0, 0.0};
    volc.magnitude = 4.2;
    mockWorld.activeEvents = {eq, volc};
    const auto digest = analyzeGlobalWeather(emptyWx, &mockWorld, 0.0);
    expect(digest.earthquakes == 1 && digest.eruptions == 1 && digest.markers.size() == 2,
           "analyzeGlobalWeather surfaces active Earthquake and Volcanic Eruption markers");
    expect(digest.markers[0].kind == WeatherMarkerKind::Volcano && digest.markers[0].badge == "VOLC"
           && isSevereWeatherMarker(digest.markers[0].kind)
           && std::string_view(weatherMarkerPinClass(digest.markers[0].kind)) == "pin-volc",
           "Volcano marker has VOLC badge, severe priority, and pin-volc class");
    expect(digest.markers[1].kind == WeatherMarkerKind::Earthquake && digest.markers[1].badge == "EQ"
           && digest.markers[1].pinLabel.find("TSUNAMI") != std::string::npos
           && isSevereWeatherMarker(digest.markers[1].kind)
           && std::string_view(weatherMarkerPinClass(digest.markers[1].kind)) == "pin-eq",
           "Submarine M7.6 earthquake surfaces as TSUNAMI/EQ severe pin with pin-eq class");
}

void testTsunamiWaterline() {
    using namespace derivean::render;
    derivean::Frame frame{};
    frame.eye = {0.0, 2.0, 0.0};
    frame.ground = -40.0;
    frame.overOcean = true;
    frame.waterLevel = 3.0;
    frame.waves.tsunamis.push_back({200.0, 300.0, 3.0, 40.0, 0.05, 0.0});
    UnderwaterState state;
    WaveUniforms waves;
    UnderwaterUniforms underwater;
    updateWaterAndUnderwater(state, frame, nullptr, {}, {}, 1.0f / 60.0f, 1920, 1080, waves, underwater);
    expect(state.waterMode == 1 && state.eyeDepth == 1.0f && waves.tsunamiOrigin.z == 1.0f,
           "A marine tsunami crest above the wind-wave envelope enables the underwater pass");

    // Standing atop solid walkable frozen freshwater ice stays dry (no false underwater pass) and packs thermal uniforms.
    derivean::Frame iceFrame{};
    iceFrame.eye = {0.0, 11.62, 0.0};
    iceFrame.ground = 2.0;
    iceFrame.overOcean = false;
    iceFrame.waterLevel = 10.0;
    iceFrame.weather.temperature = -14.0;
    iceFrame.weather.snowpack = 12.0;
    iceFrame.waves.freshwaterIce = 1.0;
    iceFrame.waves.freshwaterIceThicknessM = 0.38;
    UnderwaterState iceState;
    WaveUniforms iceWaves;
    UnderwaterUniforms iceUw;
    updateWaterAndUnderwater(iceState, iceFrame, nullptr, {}, {}, 1.0f / 60.0f, 1920, 1080, iceWaves, iceUw);
    expect(iceState.waterMode == 0 && !iceState.wasSubmerged
           && iceWaves.flowMeta.w == 1.0f && std::abs(iceWaves.freshAbsorption.w - (-14.0f)) < 1e-4f
           && iceWaves.freshScatter.w > 0.5f && std::abs(iceWaves.absorption.w - 10.0f) < 1e-4f,
           "Walkable frozen lake keeps underwater pass dry and packs freshwater ice/temp/snow/refElev uniforms");

    // Camera submerged 5 cm beneath frozen lake ceiling MUST still enter underwater mode (no dry-air flash).
    derivean::Frame subIceFrame = iceFrame;
    subIceFrame.eye = {0.0, 9.95, 0.0};
    UnderwaterState subIceState;
    WaveUniforms subIceWaves;
    UnderwaterUniforms subIceUw;
    updateWaterAndUnderwater(subIceState, subIceFrame, nullptr, {}, {}, 1.0f / 60.0f, 1920, 1080, subIceWaves, subIceUw);
    expect(subIceState.waterMode == 2 && subIceState.wasSubmerged,
           "Camera submerged beneath a frozen lake surface activates the underwater pass");

    // Deep-ocean observer (seabed -3000 m, sea surface 0 m) anchors lapse reference at waterLevel (0 m), never seabed.
    derivean::Frame deepSeaFrame{};
    deepSeaFrame.eye = {0.0, 12.0, 0.0};
    deepSeaFrame.ground = -3000.0;
    deepSeaFrame.overOcean = true;
    deepSeaFrame.waterLevel = 0.0;
    deepSeaFrame.weather.temperature = 18.0;
    UnderwaterState deepSeaState;
    WaveUniforms deepSeaWaves;
    UnderwaterUniforms deepSeaUw;
    updateWaterAndUnderwater(deepSeaState, deepSeaFrame, nullptr, {}, {}, 1.0f / 60.0f, 1920, 1080, deepSeaWaves, deepSeaUw);
    expect(std::abs(deepSeaWaves.absorption.w - 0.0f) < 1e-4f,
           "Deep-ocean observer anchors lapse reference at sea surface rather than submerged seabed");

    // Physical 22-deg ice halo & parhelia optics (Tape 1994; Greenler 1980).
    const auto clearWarm = computeIceOptics(0.0f, 0.0f, 0.0f, 18.0, 0.45, 0.0, 4.0, 100.0);
    const auto thinCirrus = computeIceOptics(0.60f, 0.55f, 0.05f, 5.0, 0.55, 0.0, 4.0, 100.0);
    const auto blockedOvercast = computeIceOptics(0.60f, 0.55f, 8.5f, 5.0, 0.80, 0.0, 4.0, 100.0);
    const auto diamondDust = computeIceOptics(0.0f, 0.0f, 0.0f, -20.0, 0.85, 0.05, 2.0, 200.0);
    expect(clearWarm.haloStrength == 0.0f && clearWarm.parheliaStrength == 0.0f,
           "clear warm sky produces zero ice halo or sundogs");
    expect(thinCirrus.haloStrength > 0.5f && thinCirrus.parheliaStrength > 0.35f,
           "thin cirrostratus produces strong 22-deg halo and parhelia");
    expect(blockedOvercast.haloStrength < 0.05f && blockedOvercast.parheliaStrength < 0.05f,
           "thick lower overcast suppresses cirrus 22-deg halo and parhelia");
    expect(diamondDust.haloStrength > 0.65f && diamondDust.parheliaStrength > 0.65f,
           "polar diamond dust produces strong 22-deg halo and vivid sundogs even without cirrus");

    // Field Inspector formats freshwater ice thickness and planetary impact craters when present.
    derivean::Inspection iceInsp{
        {"Hydrology / Freshwater ice cover", 0.95},
        {"Hydrology / Freshwater ice m", 0.28},
        {"Impacts / Preserved craters", 42.0},
        {"Impacts / Nearest crater km", 3.2},
        {"Impacts / Nearest crater diam km", 18.5},
        {"Impacts / Nearest crater age Myr", 215.0},
        {"Impacts / Inside crater", 1.0},
    };
    const std::string iceRml = derivean::app::formatInspectionRml(iceInsp);
    expect(iceRml.find("Freshwater ice: 95% (0.28 m)") != std::string::npos
           && iceRml.find("Crater: INSIDE D18.5 km (215 Myr") != std::string::npos,
           "Field Inspector displays freshwater ice cover/thickness and enclosing impact crater telemetry");

    // Active bolide/impactor surfaces as severe IMP pin on the 3D globe.
    derivean::GlobalWeatherMap impWx{};
    derivean::planet::World impWorld{};
    derivean::impacts::ImpactEvent impEv{};
    impEv.id = 99;
    impEv.unitDir = {0.0, 0.0, 1.0};
    impEv.tntKilotons = 2400.0;
    impEv.airburstAltM = 0.0;
    impEv.craterDiameterM = 1600.0;
    impWorld.activeImpacts = {impEv};
    const auto impDigest = derivean::app::analyzeGlobalWeather(impWx, &impWorld, 0.0);
    expect(impDigest.impacts == 1 && impDigest.markers.size() == 1
           && impDigest.markers[0].kind == derivean::app::WeatherMarkerKind::Impact
           && impDigest.markers[0].badge == "IMP"
           && impDigest.markers[0].pinLabel.find("IMPACT 2.4 Mt") != std::string::npos
           && derivean::app::isSevereWeatherMarker(impDigest.markers[0].kind)
           && std::string_view(derivean::app::weatherMarkerPinClass(impDigest.markers[0].kind)) == "pin-imp",
           "Live asteroid impact surfaces as severe IMP pin with yield and pin-imp class on 3D globe");
}

void testLavaLight() {
    derivean::Frame frame{};
    frame.eye = {6.0, 2.0, 0.0};
    frame.volcanicFlows.push_back({.floor = {0.0, 0.0, 0.0}, .depthM = 1.0f, .radiusM = 5.0f,
                                  .temperatureK = 1450.0f, .kind = derivean::VolcanicFlowKind::Lava});
    frame.volcanicFlows.push_back({.floor = {0.0, 1.0, 0.0}, .depthM = 2.0f, .radiusM = 5.0f,
                                  .temperatureK = 1300.0f, .kind = derivean::VolcanicFlowKind::Pyroclastic});
    frame.volcanicFlows.push_back({.floor = {0.0, 1.0, 0.0}, .depthM = 1.0f, .radiusM = 5.0f,
                                  .temperatureK = 620.0f, .kind = derivean::VolcanicFlowKind::Lava});
    derivean::render::SkyUniforms sky{};
    derivean::render::applyLavaLight(sky, frame, {}, derivean::render::surfaceFlows(frame.volcanicFlows).lavaLights);
    expect(sky.lavaLightMeta.x == 0.0f, "buried hot lava and dense ash do not illuminate nearby banks");

    frame.volcanicFlows.back().coreTemperatureK = 1450.0f;
    const auto edge = derivean::render::surfaceFlows(frame.volcanicFlows);
    expect(edge.lavaLights.size() == 4 && edge.lavaLights.front().surface[1] == 1.5,
           "the four exposed glowing sides illuminate around a cold lava surface");

    frame.volcanicFlows.back().temperatureK = 1400.0f;
    frame.volcanicFlows.back().coreTemperatureK = 0.0f;
    frame.primordialTemperatureK = 1900.0f;
    frame.primordialLavaLights.push_back({{5.0, 0.0, 0.0}, 4.0f, 1900.0f});
    derivean::render::applyLavaLight(sky, frame, {4.0, 0.0, 0.0}, derivean::render::surfaceFlows(frame.volcanicFlows).lavaLights);
    expect(sky.lavaLightMeta.x == 2.0f && sky.lavaLightMeta.y == 1900.0f && sky.lavaLightPosition[0].x == 1.0f &&
           sky.lavaLightRadiance[0].r > sky.lavaLightRadiance[1].r &&
           sky.lavaLightRadiance[1].r > sky.lavaLightRadiance[1].g && sky.lavaLightRadiance[1].g > sky.lavaLightRadiance[1].b,
           "exposed lava and primordial melt are warm local emitters positioned in render space");
}

void testGlobePointerOwnership() {
    using derivean::app::handleInputEvent;
    derivean::app::InputState input;
    input.globeOpen = true;
    const float distance = input.globeView.distance;

    SDL_Event wheel{};
    wheel.type = SDL_EVENT_MOUSE_WHEEL;
    wheel.wheel.y = 1.0f;
    handleInputEvent(input, wheel, nullptr, true);
    expect(input.globeView.distance == distance, "a panel scroll does not zoom the planet");
    handleInputEvent(input, wheel, nullptr);
    expect(input.globeView.distance < distance, "a scroll outside panels zooms the planet");

    SDL_Event button{};
    button.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
    button.button.button = SDL_BUTTON_LEFT;
    handleInputEvent(input, button, nullptr, true);
    expect(!input.globeDragging, "a panel click does not start an orbital drag");
    handleInputEvent(input, button, nullptr);
    expect(input.globeDragging, "a click outside panels starts an orbital drag");
    button.type = SDL_EVENT_MOUSE_BUTTON_UP;
    handleInputEvent(input, button, nullptr, true);
    expect(!input.globeDragging && input.globeOpen && !input.queuedTeleportSphere,
        "releasing over a panel ends the drag without teleporting");
}

void testDoubleSpaceFlight() {
    derivean::app::InputState in{};
    auto sendKey = [&](SDL_Keycode key, uint64_t timeMs) {
        SDL_Event ev{};
        ev.type = SDL_EVENT_KEY_DOWN;
        ev.key.key = key;
        ev.key.repeat = false;
        ev.key.timestamp = timeMs * 1000000ULL;
        derivean::app::handleInputEvent(in, ev, nullptr);
    };

    // Pressing F in gameplay mode must NOT toggle flight (replaced by double-Space).
    sendKey(SDLK_F, 1000);
    expect(!in.queuedFlyToggle, "F key does not toggle flight in gameplay mode");

    // Single Space queues jump only.
    sendKey(SDLK_SPACE, 2000);
    expect(in.queuedJump && !in.queuedFlyToggle, "Single Space queues jump without toggling flight");
    in.queuedJump = false;

    // Second Space > 280 ms later is another jump, not flight.
    sendKey(SDLK_SPACE, 2400);
    expect(in.queuedJump && !in.queuedFlyToggle, "Slow second Space (>280 ms) does not toggle flight");
    in.queuedJump = false;

    // Rapid double-Space within 280 ms toggles flight and suppresses jump.
    sendKey(SDLK_SPACE, 2550);
    expect(in.queuedFlyToggle && !in.queuedJump, "Double-Space within 280 ms toggles flight");
    in.queuedFlyToggle = false;

    // In Globe mode, F still toggles Unlit.
    in.globeOpen = true;
    sendKey(SDLK_F, 3500);
    expect(in.globeView.unlit && !in.queuedFlyToggle, "F key toggles Globe Unlit without toggling flight");
}

void testCheckpointStoreAndGlobeLanding() {
    namespace fs = std::filesystem;
    const fs::path testDir = fs::path(".out") / "test-checkpoints-native";
    std::error_code ec;
    fs::remove_all(testDir, ec);

    {
        derivean::app::CheckpointStore store(testDir, 4);
        const auto testSpec = derivean::grid::PlanetaryGridSpec::fromLevels(2, 2, 4);
        const auto p10 = derivean::planet::evolvePlanet(777, 10.0e6, testSpec);
        const auto p30 = derivean::planet::seekPlanet(p10, 30.0e6);
        expect(store.save(p10), "CheckpointStore saves 10 Myr checkpoint");
        expect(store.save(p30), "CheckpointStore saves 30 Myr checkpoint");

        const auto near20 = store.loadNearest(777, 20.0e6, nullptr, -1.0, testSpec);
        expect(near20 != nullptr && near20->time == p10.time && near20->topography.elevation == p10.topography.elevation,
               "CheckpointStore loadNearest(20 Myr) returns exact 10 Myr checkpoint");

        const auto near50 = store.loadNearest(777, 50.0e6, nullptr, -1.0, testSpec);
        expect(near50 != nullptr && near50->time == p30.time && near50->topography.elevation == p30.topography.elevation,
               "CheckpointStore loadNearest(50 Myr) returns exact 30 Myr checkpoint");

        const auto wrongSpec = store.loadNearest(777, 50.0e6, nullptr, -1.0, derivean::planet::productionGridSpec());
        expect(wrongSpec == nullptr,
               "CheckpointStore rejects checkpoints whose PlanetaryGridSpec does not match requested profile");

        // Corrupt the 30 Myr checkpoint file and verify graceful CRC32 fallback to 10 Myr.
        fs::path newestFile;
        uintmax_t newestAge = 0;
        for (const auto& entry : fs::directory_iterator(testDir, ec)) {
            if (entry.path().extension() != ".drvc") continue;
            const std::string stem = entry.path().stem().string();
            const size_t yPos = stem.rfind("_y");
            if (yPos != std::string::npos) {
                const uintmax_t age = std::strtoull(stem.c_str() + yPos + 2, nullptr, 10);
                if (age > newestAge) {
                    newestAge = age;
                    newestFile = entry.path();
                }
            }
        }
        expect(!newestFile.empty(), "Found newest checkpoint file on disk");
        {
            std::fstream f(newestFile, std::ios::binary | std::ios::in | std::ios::out);
            f.seekp(-1, std::ios::end);
            char b = 0;
            f.read(&b, 1);
            f.seekp(-1, std::ios::end);
            b ^= 0x5A;
            f.write(&b, 1);
        }
        const auto fallback = store.loadNearest(777, 50.0e6, nullptr, -1.0, testSpec);
        expect(fallback != nullptr && fallback->time == p10.time,
               "Corrupt newest checkpoint skipped cleanly with fallback to prior valid checkpoint");

        // Verify physicsModelVersion & gridSpec mismatch rejection even when CheckpointSchemaVersion matches,
        // plus bit-exact round-trip when both versions match.
        {
            const uint32_t savedPhysicsVer = derivean::planet::PhysicsModelVersion;
            const auto bytes = derivean::planet::serializePlanet(p30, savedPhysicsVer);
            const auto hdr = derivean::planet::peekCheckpoint(bytes);
            expect(hdr.has_value()
                       && hdr->schemaVersion == derivean::planet::CheckpointSchemaVersion
                       && hdr->physicsModelVersion == savedPhysicsVer
                       && hdr->gridSpec == testSpec,
                   "Checkpoint header exposes matching schemaVersion, physicsModelVersion, and gridSpec");

            const auto exact = derivean::planet::loadCheckpoint(bytes, nullptr, savedPhysicsVer, testSpec);
            expect(exact.status == derivean::planet::CheckpointStatus::Ok
                       && exact.planet.has_value()
                       && exact.planet->time == p30.time
                       && exact.planet->topography.elevation == p30.topography.elevation
                       && exact.planet->crust.felsic == p30.crust.felsic
                       && exact.planet->crust.basalt == p30.crust.basalt,
                   "Matching schema + physicsModelVersion + gridSpec round-trips bit-identically");

            const auto gridMismatch = derivean::planet::loadCheckpoint(
                bytes, nullptr, savedPhysicsVer, derivean::planet::productionGridSpec());
            expect(gridMismatch.status == derivean::planet::CheckpointStatus::GridSpecMismatch
                       && !gridMismatch.planet.has_value(),
                   "Checkpoint with mismatched PlanetaryGridSpec returns GridSpecMismatch");

            const auto mismatch = derivean::planet::loadCheckpoint(bytes, nullptr, savedPhysicsVer + 1, testSpec);
            expect(mismatch.status == derivean::planet::CheckpointStatus::PhysicsModelMismatch
                       && mismatch.header.has_value()
                       && mismatch.header->physicsModelVersion == savedPhysicsVer
                       && !mismatch.planet.has_value()
                       && !derivean::planet::deserializePlanet(bytes, nullptr, savedPhysicsVer + 1, testSpec).has_value(),
                   "Checkpoint saved under physicsModelVersion N is rejected under N+1 even when schema matches");

            // Write a newer 30 Myr checkpoint with stale physicsModelVersion into testDir:
            // CheckpointStore must reject it and fall back to the valid 10 Myr checkpoint.
            const auto staleBytes = derivean::planet::serializePlanet(p30, savedPhysicsVer + 1);
            const fs::path stalePath = testDir / "s777_g2-2-4_y30000000_stale.drvc";
            {
                std::ofstream out(stalePath, std::ios::binary | std::ios::trunc);
                out.write(reinterpret_cast<const char*>(staleBytes.data()),
                          static_cast<std::streamsize>(staleBytes.size()));
            }
            const auto afterStale = store.loadNearest(777, 50.0e6, nullptr, -1.0, testSpec);
            expect(afterStale != nullptr && afterStale->time == p10.time,
                   "CheckpointStore rejects stale-physics checkpoint and falls back to valid checkpoint");

            // Verify DERIVEAN_DISABLE_CHECKPOINT_CACHE=1 bypasses disk cache reads cleanly.
#ifdef _WIN32
            _putenv_s("DERIVEAN_DISABLE_CHECKPOINT_CACHE", "1");
#else
            setenv("DERIVEAN_DISABLE_CHECKPOINT_CACHE", "1", 1);
#endif
            const auto bypassed = store.loadNearest(777, 50.0e6, nullptr, -1.0, testSpec);
            expect(bypassed == nullptr,
                   "DERIVEAN_DISABLE_CHECKPOINT_CACHE=1 bypasses CheckpointStore disk reads");
#ifdef _WIN32
            _putenv_s("DERIVEAN_DISABLE_CHECKPOINT_CACHE", "");
#else
            unsetenv("DERIVEAN_DISABLE_CHECKPOINT_CACHE");
#endif
            const auto restoredAfterBypass = store.loadNearest(777, 50.0e6, nullptr, -1.0, testSpec);
            expect(restoredAfterBypass != nullptr && restoredAfterBypass->time == p10.time,
                   "Unsetting DERIVEAN_DISABLE_CHECKPOINT_CACHE re-enables disk cache loads");
        }
    }
    fs::remove_all(testDir, ec);

    // Verify Stop vs Land separation on the interactive orbital globe.
    derivean::app::InputState in{};
    in.globeOpen = true;
    auto sendClickCenter = [&](bool worldActive, bool canLandOnGlobe) {
        SDL_Event down{};
        down.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
        down.button.button = SDL_BUTTON_LEFT;
        down.button.x = 720.0f;
        down.button.y = 450.0f;
        derivean::app::handleInputEvent(in, down, nullptr, false, worldActive, canLandOnGlobe);
        SDL_Event up = down;
        up.type = SDL_EVENT_MOUSE_BUTTON_UP;
        derivean::app::handleInputEvent(in, up, nullptr, false, worldActive, canLandOnGlobe);
    };

    // While Evolving (canLandOnGlobe = false), clicking globe must NOT land; Space requests Stop.
    sendClickCenter(false, false);
    expect(!in.queuedLandingSphere.has_value(), "Clicking globe while Evolving does NOT land");
    SDL_Event sp{};
    sp.type = SDL_EVENT_KEY_DOWN;
    sp.key.key = SDLK_SPACE;
    derivean::app::handleInputEvent(in, sp, nullptr, false, false, false);
    expect(in.globeStopResumeRequested, "Space on live globe requests Stop/Continue");
    in.globeStopResumeRequested = false;

    // While PausedOnGlobe (canLandOnGlobe = true), clicking globe picks landing coordinate.
    sendClickCenter(false, true);
    expect(in.queuedLandingSphere.has_value(), "Clicking globe while PausedOnGlobe queues landing coordinate");

    // Verify downstream @app / DayTime consumption of WorldSnapshot & RegionalFieldPatch
    // with current PhysicsModelVersion and production Standard PlanetaryGridSpec.
    {
        expect(derivean::planet::productionGridSpec() == derivean::grid::PlanetaryGridSpec::standard(),
               "productionGridSpec matches PlanetaryGridSpec::standard()");
        auto p = derivean::planet::evolvePlanet(778, 10.0e6, derivean::grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        auto w = derivean::planet::makeWorld(std::move(p), 10.0e6, 16);
        const auto snap = derivean::planet::publishWorldSnapshot(w);
        const auto patch = derivean::planet::sampleRegionalPatch(w, {1.0, 0.0, 0.0}, 300'000.0);
        expect(snap.materialMemory && snap.structuralMemory && snap.processMemory
                   && snap.metadata.physicsModelVersion == derivean::planet::PhysicsModelVersion
                   && patch.materialMemory == snap.materialMemory && std::isfinite(patch.meanElevationM),
               "Downstream WorldSnapshot & RegionalFieldPatch expose immutable 3-memory blocks cleanly");
    }
}

void testAsyncGameRetryCausality() {
    derivean::PlanetOptions options{};
    options.age = 0.0;
    options.threads = 2;
    options.cubeReach = 64;
    derivean::Game game(options);
    derivean::Command hold{};
    derivean::advance(game, hold);

    const double interval = derivean::weather::WeatherStepSeconds;
    auto& w = game.nature.sphere;
    const double start = game.calendar.seconds;
    const double target = start + 4.0 * interval;
    w.planet.pendingYears = 0.0;
    w.planet.geologyPolicy = {.minDtYears = 1.0e-6, .maxRetryHalvings = 1};
    w.planet.nextStepYears = 4.0 * interval / derivean::astronomy::JulianYear;
    auto makeFault = [] {
        return std::make_shared<derivean::planet::GeologyFaultInjection>(
            derivean::planet::GeologyFaultInjection{derivean::planet::GeologyFaultKind::NonFiniteElevation, 1});
    };
    w.planet.faultInjection = makeFault();
    auto jump = w;
    jump.planet.faultInjection = makeFault();
    const bool jumpCommitted = derivean::planet::advanceWorld(jump, target, 8, &*game.nature.crew);

    derivean::Command tick{};
    tick.active = true;
    tick.elapsed = 0.1;
    tick.timeRate = 1.0;
    int asyncCount = 0;
    for (int i = 1; i <= 4; ++i) {
        game.calendar.seconds = start + double(i) * interval - tick.elapsed;
        derivean::advance(game, tick);
        asyncCount += int(game.airJobs.inFlight);
        for (int attempt = 0; attempt < 2000 && game.airJobs.inFlight; ++attempt) {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
            derivean::advance(game, hold);
        }
        expect(!game.airJobs.inFlight, "Background AirJob finishes cleanly inside frame test");
    }
    expect(jumpCommitted && asyncCount == 3
               && w.planet.time == jump.planet.time
               && w.planet.topography.elevation == jump.planet.topography.elevation
               && w.lastGeologyStatus.retriesUsed == 1
               && w.air.timeSeconds == jump.air.timeSeconds
               && w.air.temperature == jump.air.temperature
               && w.air.eastWind == jump.air.eastWind
               && w.air.northWind == jump.air.northWind,
           "Game::advance 4 incremental frames across dt/2 retry commit match single calendar jump bit-for-bit (0 K diff)");

    auto staleAir = w.air;
    staleAir.temperature[0] = -999.0;
    game.airJobs.inFlight = true;
    game.airJobs.finished->post(derivean::AirJobResult{game.airJobs.tickets, w.snapshotRevision - 1, std::move(staleAir), {}});
    derivean::advance(game, hold);
    expect(w.air.temperature[0] != -999.0 && !game.airJobs.inFlight,
           "Game::advance rejects stale-revision AirJobResult");

    auto matchingAir = w.air;
    matchingAir.temperature[0] = 1234.0;
    game.airJobs.inFlight = true;
    game.airJobs.finished->post(derivean::AirJobResult{game.airJobs.tickets, w.snapshotRevision, std::move(matchingAir), {}});
    derivean::advance(game, hold);
    expect(w.air.temperature[0] == 1234.0 && !game.airJobs.inFlight,
           "Game::advance accepts matching-revision in-horizon AirJobResult");
}

void testStartupMenuAndNoLiveSpeedUp() {
    using namespace derivean::app;

    // 1. Embedded hud.rml includes pre-generation startup controls & saved worlds, and zero live speed-up (>1x) buttons.
    const auto rmlView = getAppResource("ui/hud.rml");
    const std::string_view rml(reinterpret_cast<const char*>(rmlView.data), rmlView.size);
    expect(rml.find("btn-generate-world") != std::string_view::npos
               && rml.find("btn-age-100m") != std::string_view::npos
               && rml.find("btn-age-500m") != std::string_view::npos
               && rml.find("btn-age-1g") != std::string_view::npos
               && rml.find("btn-age-46g") != std::string_view::npos
               && rml.find("menu-saved-section") != std::string_view::npos
               && rml.find("btn-saved-world-0") != std::string_view::npos
               && rml.find("btn-jump-year") != std::string_view::npos,
           "hud.rml exposes startup seed/age presets, Generate World, Saved Worlds list, and discrete +1y jump");
    expect(rml.find("btn-rate-60") == std::string_view::npos
               && rml.find("btn-rate-600") == std::string_view::npos
               && rml.find("btn-rate-3600") == std::string_view::npos,
           "hud.rml has zero live Day-Time speed-up (>1x) controls");
    const auto rcssView = getAppResource("ui/hud.rcss");
    const std::string_view rcss(reinterpret_cast<const char*>(rcssView.data), rcssView.size);
    expect(rml.find("input-seed-error") != std::string_view::npos
               && rml.find("input-age-error") != std::string_view::npos
               && rcss.find(".field-error") != std::string_view::npos
               && rcss.find("input.text-input.invalid") != std::string_view::npos,
           "hud.rml and hud.rcss include visible Seed/Age validation error elements and invalid styles");

    // 2. Startup menu cannot be dismissed via Esc before a world session starts, while in-session menu toggles normally.
    InputState in{};
    in.menuOpen = true;
    SDL_Event esc{};
    esc.type = SDL_EVENT_KEY_DOWN;
    esc.key.key = SDLK_ESCAPE;
    handleInputEvent(in, esc, nullptr, false, /*worldActive=*/false, /*canLandOnGlobe=*/false, /*canCloseMenu=*/false);
    expect(in.menuOpen, "Esc keeps pre-generation startup menu open when no world session exists");
    handleInputEvent(in, esc, nullptr, false, /*worldActive=*/false, /*canLandOnGlobe=*/false, /*canCloseMenu=*/true);
    expect(!in.menuOpen, "Esc closes menu cleanly once a world session exists");

    // 3. '[' and ']' hotkeys no longer speed up timeRate; '0' toggles Pause (0) / 1x; buildEngineCommand clamps >1x to 1x.
    in.menuOpen = false;
    in.globeOpen = false;
    in.timeRate = 1.0;
    SDL_Event keyEv{};
    keyEv.type = SDL_EVENT_KEY_DOWN;
    keyEv.key.key = SDLK_RIGHTBRACKET;
    handleInputEvent(in, keyEv, nullptr, false, true);
    expect(in.timeRate == 1.0, "']' hotkey does not raise timeRate above 1x");
    keyEv.key.key = SDLK_LEFTBRACKET;
    handleInputEvent(in, keyEv, nullptr, false, true);
    expect(in.timeRate == 1.0, "'[' hotkey does not alter timeRate");
    keyEv.key.key = SDLK_0;
    handleInputEvent(in, keyEv, nullptr, false, true);
    expect(in.timeRate == 0.0, "'0' hotkey pauses real-time clock");
    handleInputEvent(in, keyEv, nullptr, false, true);
    expect(in.timeRate == 1.0, "'0' hotkey resumes strictly 1x real-time clock");

    in.timeRate = 3600.0;
    const auto clampedCmd = buildEngineCommand(in, 0.05, false);
    expect(clampedCmd.timeRate == 1.0, "buildEngineCommand clamps any positive timeRate strictly to 1.0x");

    // 4. Engine Game::advance clamps Command::timeRate > 1.0 to strictly 1.0x while preserving discrete timeJump.
    derivean::PlanetOptions opts{};
    opts.age = 0.0;
    opts.threads = 1;
    opts.cubeReach = 64;
    derivean::Game game(opts);
    const double t0 = game.calendar.seconds;
    derivean::advance(game, derivean::Command{.elapsed = 0.1, .active = true, .timeRate = 3600.0});
    expect(std::abs((game.calendar.seconds - t0) - 0.1) < 1e-9,
           "Game::advance clamps timeRate=3600x to strictly 1.0x real-time (0.1 s per 0.1 s elapsed)");
    const double t1 = game.calendar.seconds;
    derivean::advance(game, derivean::Command{.elapsed = 0.0, .active = false, .timeRate = 0.0, .timeJump = 3600.0});
    expect(std::abs((game.calendar.seconds - t1) - 3600.0) < 1e-9,
           "Game::advance preserves exact discrete timeJump (+3600 s)");

    // 5. DayTimeClock + buildEngineCommand + Game::advance:
    //    - Ten 100 ms frames advance 1x Day-Time by exact 1.0 s while keeping physics substeps bounded (<= 50 ms/frame).
    //    - Nonuniform intervals (sub-ms, 16 ms, 125 ms, 310 ms) track exact 1x wall time with zero loss.
    //    - Active -> pause transition after a stall (Esc menu, M/I globe, 0/HUD timeRate=0) preserves the final
    //      elapsed active wall-clock slice (<= kDayTimeSuspendRebaseSec), keeps physics bounded/paused, zeroes
    //      subsequent paused frames, and rebases cleanly on resume with zero pause leakage.
    //    - Suspend gap (> kDayTimeSuspendRebaseSec) triggers explicit rebase (0 s calendar advance), including on pause.
    {
        DayTimeClock wallClock{};
        InputState simIn{};
        simIn.menuOpen = false;
        simIn.globeOpen = false;
        simIn.timeRate = 1.0;

        auto dispatchFrame = [&](double wallNow, double rawDt) {
            const bool simActive = !simIn.menuOpen && !simIn.globeOpen;
            const auto slice = sampleDayTimeClock(wallClock, wallNow, rawDt, simActive, simIn.timeRate);
            const auto cmd = buildEngineCommand(simIn, slice, false);
            const double clkBefore = game.clock;
            const double calBefore = game.calendar.seconds;
            const auto frame = derivean::advance(game, cmd);
            expect((game.clock - clkBefore) <= kMaxPhysicsFrameSec + 1.0 / 120.0 + 1e-6,
                   "Physics substeps stay strictly bounded to <= 50 ms per frame");
            return std::tuple{slice, cmd, frame, game.calendar.seconds - calBefore, game.clock - clkBefore};
        };

        double nowSec = 10.0;
        const auto startSlice = sampleDayTimeClock(wallClock, nowSec, 1.0 / 60.0, true, simIn.timeRate);
        expect(startSlice.rebased && startSlice.calendarDt == 0.0 && !startSlice.closingActive && wallClock.rebaseCount == 1,
               "DayTimeClock rebases cleanly on initial start");

        const double calStart = game.calendar.seconds;
        const double physStart = game.clock;
        for (int i = 0; i < 10; ++i) {
            nowSec += 0.100;
            const auto [slice, cmd, frame, dCal, dClk] = dispatchFrame(nowSec, 0.100);
            expect(!slice.rebased && !slice.closingActive
                       && std::abs(slice.physicsDt - kMaxPhysicsFrameSec) < 1e-12
                       && std::abs(slice.calendarDt - 0.100) < 1e-12
                       && std::abs(dCal - 0.100) < 1e-9,
                   "100 ms stalled frame clamps physicsDt to 50 ms while keeping exact 100 ms calendarDt");
            (void)cmd; (void)frame; (void)dClk;
        }
        expect(std::abs((game.calendar.seconds - calStart) - 1.0) < 1e-6,
               "Ten 100 ms frames advance Day-Time by exact 1.0 s at 1x");
        expect(std::abs((game.clock - physStart) - 0.5) < 1.0 / 120.0 + 1e-6,
               "Ten 100 ms frames advance bounded physics clock by ~0.5 s");

        // Long active frame (4.0 s stall) -> Esc pause menu -> paused frames -> Esc resume:
        // verifies the 4.0 s active slice is preserved, paused frames add 0 s, and resume rebases cleanly.
        {
            nowSec += 0.016;
            const auto [s0, c0, f0, dCal0, dClk0] = dispatchFrame(nowSec, 0.016);
            expect(std::abs(dCal0 - 0.016) < 1e-9 && !s0.closingActive, "Active 16 ms frame before Esc stall advances 16 ms");
            (void)c0; (void)f0; (void)dClk0;

            // 4 s stall ends with Esc pressed (event processed before wall-clock sampling, matching main.cpp).
            SDL_Event escEv{};
            escEv.type = SDL_EVENT_KEY_DOWN;
            escEv.key.key = SDLK_ESCAPE;
            handleInputEvent(simIn, escEv, nullptr, false, /*worldActive=*/true, false, true);
            expect(simIn.menuOpen, "Esc opens pause menu");

            nowSec += 4.0;
            const auto [escSlice, escCmd, escFrame, escDCal, escDClk] = dispatchFrame(nowSec, 4.0);
            expect(!escSlice.rebased && escSlice.closingActive
                       && std::abs(escSlice.calendarDt - 4.0) < 1e-12
                       && std::abs(escSlice.physicsDt - kMaxPhysicsFrameSec) < 1e-12
                       && !escCmd.active && std::abs(escCmd.calendarCloseout - 4.0) < 1e-12
                       && !escFrame.timeJumped && std::abs(escDCal - 4.0) < 1e-9
                       && std::abs(escDClk) < 1e-12,
                   "4 s active stall -> Esc preserves exact 4.0 s active Day-Time slice and pauses physics");

            const double calPaused = game.calendar.seconds;
            for (double step : {0.10, 1.40, 3.00}) {
                nowSec += step;
                const auto [pSlice, pCmd, pFrame, pDCal, pDClk] = dispatchFrame(nowSec, step);
                expect(pSlice.calendarDt == 0.0 && !pSlice.closingActive && std::abs(pDCal) < 1e-12,
                       "Subsequent Esc-paused frames emit 0 s calendar advance");
                (void)pCmd; (void)pFrame; (void)pDClk;
            }
            expect(std::abs(game.calendar.seconds - calPaused) < 1e-12,
                   "4.5 s in Esc pause menu keeps Day-Time completely still");

            handleInputEvent(simIn, escEv, nullptr, false, /*worldActive=*/true, false, true);
            expect(!simIn.menuOpen, "Second Esc closes pause menu");
            nowSec += 2.0;
            const auto [resSlice, resCmd, resFrame, resDCal, resDClk] = dispatchFrame(nowSec, 2.0);
            expect(resSlice.rebased && resSlice.calendarDt == 0.0 && std::abs(resDCal) < 1e-12,
                   "Resuming from Esc pause rebases cleanly (0 s paused time leaked)");
            (void)resCmd; (void)resFrame; (void)resDClk;

            nowSec += 0.016;
            const auto [postSlice, postCmd, postFrame, postDCal, postDClk] = dispatchFrame(nowSec, 0.016);
            expect(!postSlice.rebased && std::abs(postDCal - 0.016) < 1e-9,
                   "Active 16 ms frame after Esc resume advances exact 16 ms");
            (void)postCmd; (void)postFrame; (void)postDClk;
        }

        // Long active frame (4.0 s stall) -> Globe toggle (M) -> paused frames -> close globe:
        {
            SDL_Event globeEv{};
            globeEv.type = SDL_EVENT_KEY_DOWN;
            globeEv.key.key = SDLK_M;
            handleInputEvent(simIn, globeEv, nullptr, false, /*worldActive=*/true, false, true);
            expect(simIn.globeOpen, "M opens player globe");

            nowSec += 4.0;
            const auto [gSlice, gCmd, gFrame, gDCal, gDClk] = dispatchFrame(nowSec, 4.0);
            expect(!gSlice.rebased && gSlice.closingActive
                       && std::abs(gSlice.calendarDt - 4.0) < 1e-12
                       && !gCmd.active && std::abs(gCmd.calendarCloseout - 4.0) < 1e-12
                       && !gFrame.timeJumped && std::abs(gDCal - 4.0) < 1e-9 && std::abs(gDClk) < 1e-12,
                   "4 s active stall -> Globe open preserves exact 4.0 s active Day-Time slice");

            const double calGlobe = game.calendar.seconds;
            for (double step : {0.50, 2.50}) {
                nowSec += step;
                const auto [pSlice, pCmd, pFrame, pDCal, pDClk] = dispatchFrame(nowSec, step);
                expect(pSlice.calendarDt == 0.0 && std::abs(pDCal) < 1e-12,
                       "Subsequent globe frames emit 0 s calendar advance");
                (void)pCmd; (void)pFrame; (void)pDClk;
            }
            expect(std::abs(game.calendar.seconds - calGlobe) < 1e-12,
                   "Time spent on globe keeps Day-Time completely still");

            handleInputEvent(simIn, globeEv, nullptr, false, /*worldActive=*/true, false, true);
            expect(!simIn.globeOpen, "Second M closes player globe");
            nowSec += 1.5;
            const auto [resSlice, resCmd, resFrame, resDCal, resDClk] = dispatchFrame(nowSec, 1.5);
            expect(resSlice.rebased && resSlice.calendarDt == 0.0 && std::abs(resDCal) < 1e-12,
                   "Closing globe rebases cleanly (0 s globe time leaked)");
            (void)resCmd; (void)resFrame; (void)resDClk;
        }

        // Long active frame (4.0 s stall) -> timeRate=0 pause ('0' hotkey / HUD pause) -> paused frames -> resume:
        {
            nowSec += 0.016;
            const auto [aSlice, aCmd, aFrame, aDCal, aDClk] = dispatchFrame(nowSec, 0.016);
            expect(std::abs(aDCal - 0.016) < 1e-9, "Active 16 ms frame before timeRate=0 stall advances 16 ms");
            (void)aSlice; (void)aCmd; (void)aFrame; (void)aDClk;

            SDL_Event pauseEv{};
            pauseEv.type = SDL_EVENT_KEY_DOWN;
            pauseEv.key.key = SDLK_0;
            handleInputEvent(simIn, pauseEv, nullptr, false, /*worldActive=*/true, false, true);
            expect(simIn.timeRate == 0.0, "'0' hotkey transitions timeRate 1.0 -> 0.0");

            nowSec += 4.0;
            const auto [tSlice, tCmd, tFrame, tDCal, tDClk] = dispatchFrame(nowSec, 4.0);
            expect(!tSlice.rebased && tSlice.closingActive
                       && std::abs(tSlice.calendarDt - 4.0) < 1e-12
                       && std::abs(tSlice.physicsDt - kMaxPhysicsFrameSec) < 1e-12
                       && tCmd.active && tCmd.timeRate == 0.0
                       && std::abs(tCmd.calendarCloseout - 4.0) < 1e-12
                       && !tFrame.timeJumped && std::abs(tDCal - 4.0) < 1e-9
                       && tDClk <= kMaxPhysicsFrameSec + 1.0 / 120.0 + 1e-6,
                   "4 s active stall -> timeRate=0 pause preserves exact 4.0 s Day-Time slice with bounded physics");

            const double calBeforePause = game.calendar.seconds;
            for (double step : {0.10, 1.40, 3.00}) {
                nowSec += step;
                const auto [pSlice, pCmd, pFrame, pDCal, pDClk] = dispatchFrame(nowSec, step);
                expect(pSlice.calendarDt == 0.0 && !pSlice.closingActive && std::abs(pDCal) < 1e-12,
                       "Paused DayTimeClock emits 0 s calendar advance");
                (void)pCmd; (void)pFrame; (void)pDClk;
            }
            expect(std::abs(game.calendar.seconds - calBeforePause) < 1e-12,
                   "4.5 s pause keeps Day-Time completely still");

            // Resume: first frame rebases (0 s advance), subsequent nonuniform frames track exact wall sum.
            handleInputEvent(simIn, pauseEv, nullptr, false, /*worldActive=*/true, false, true);
            expect(simIn.timeRate == 1.0, "Second '0' hotkey resumes timeRate=1.0");
            nowSec += 0.016;
            const auto [resumeSlice, resumeCmd, resumeFrame, resumeDCal, resumeDClk] = dispatchFrame(nowSec, 0.016);
            expect(resumeSlice.rebased && resumeSlice.calendarDt == 0.0 && std::abs(resumeDCal) < 1e-12,
                   "Resuming from pause rebases DayTimeClock so paused time never leaks");
            (void)resumeCmd; (void)resumeFrame; (void)resumeDClk;

            const double nonuniform[] = {0.0004, 0.0166, 0.125, 0.310, 0.042, 0.180};
            double expectedNonuniform = 0.0;
            for (double raw : nonuniform) {
                nowSec += raw;
                const auto [slice, cmd, frame, dCal, dClk] = dispatchFrame(nowSec, raw);
                expect(!slice.closingActive && std::abs(dCal - raw) < 1e-9,
                       "Nonuniform intervals (0.4 ms..310 ms) preserve exact 1x Day-Time");
                (void)cmd; (void)frame; (void)dClk;
                expectedNonuniform += raw;
            }
            expect(std::abs((game.calendar.seconds - calBeforePause) - expectedNonuniform) < 1e-6,
                   "Nonuniform frames after resume advance Day-Time by exact wall-clock sum (including sub-ms and >50 ms stalls)");
        }

        // Suspend / debugger pause gap (> kDayTimeSuspendRebaseSec) rebases instead of fast-forwarding,
        // both during active play and when pausing right after wake.
        const double calBeforeSuspend = game.calendar.seconds;
        nowSec += kDayTimeSuspendRebaseSec + 35.0;
        const auto [suspendSlice, suspendCmd, suspendFrame, suspendDCal, suspendDClk] =
            dispatchFrame(nowSec, kDayTimeSuspendRebaseSec + 35.0);
        expect(suspendSlice.rebased && suspendSlice.calendarDt == 0.0 && !suspendSlice.closingActive
                   && std::abs(suspendDCal) < 1e-12,
               "Gap > kDayTimeSuspendRebaseSec triggers explicit suspend rebase (0 s advance)");
        (void)suspendCmd; (void)suspendFrame; (void)suspendDClk;
        expect(std::abs(game.calendar.seconds - calBeforeSuspend) < 1e-12,
               "Suspend gap does not jump Day-Time");
        nowSec += 0.150;
        const auto [postSuspend, postSCmd, postSFrame, postSDCal, postSDClk] = dispatchFrame(nowSec, 0.150);
        expect(std::abs((game.calendar.seconds - calBeforeSuspend) - 0.150) < 1e-6,
               "1x Day-Time resumes exact wall-clock tracking immediately after suspend rebase");
        (void)postSuspend; (void)postSCmd; (void)postSFrame; (void)postSDClk;

        // Suspend gap (> kDayTimeSuspendRebaseSec) ending with Esc pause must STILL rebase (0 s advance).
        const double calBeforeSleepEsc = game.calendar.seconds;
        simIn.menuOpen = true;
        nowSec += kDayTimeSuspendRebaseSec + 15.0;
        const auto [sleepEscSlice, sleepEscCmd, sleepEscFrame, sleepEscDCal, sleepEscDClk] =
            dispatchFrame(nowSec, kDayTimeSuspendRebaseSec + 15.0);
        expect(sleepEscSlice.rebased && sleepEscSlice.calendarDt == 0.0 && !sleepEscSlice.closingActive
                   && std::abs(sleepEscDCal) < 1e-12
                   && std::abs(game.calendar.seconds - calBeforeSleepEsc) < 1e-12,
               "Suspend gap > kDayTimeSuspendRebaseSec followed by Esc pause still triggers suspend rebase (0 s)");
        (void)sleepEscCmd; (void)sleepEscFrame; (void)sleepEscDClk;
    }

    // 6. Startup/Pause WorldFormState validation & submission:
    //    Invalid age (e.g. "500 Myr foo") MUST keep the form open, surface a field error, preserve stagedAgeYears,
    //    and NEVER silently invoke onBuildWorld with the previous 4.60 Gyr age.
    {
        WorldFormState form{};
        resetWorldForm(form, 42, 4.6e9, /*open=*/true);
        int buildCalls = 0;
        uint64_t builtSeed = 0;
        double builtAge = -1.0;
        auto onBuild = [&](uint64_t s, double a) {
            ++buildCalls;
            builtSeed = s;
            builtAge = a;
            form.open = false;
        };

        // Typing "500 Myr foo" with default 4.60 Gyr staged must fail validation and NOT start generation.
        const bool badSubmit = submitWorldForm(form, "42", "500 Myr foo", onBuild);
        expect(!badSubmit && buildCalls == 0 && form.open
                   && form.seedError.empty() && !form.ageError.empty()
                   && std::abs(form.stagedAgeYears - 4.6e9) < 1.0,
               "Submitting '500 Myr foo' rejects generation, keeps form open, surfaces ageError, and never fires callback");

        // Editing to still-invalid text keeps the field error visible; fixing it to "500 Myr" clears ageError cleanly.
        const auto stillBad = onWorldFormAgeChanged(form, "500 Myr fo");
        expect(!stillBad.has_value() && !form.ageError.empty(),
               "Age field error remains visible while input is still invalid");
        const auto nowValid = onWorldFormAgeChanged(form, "500 Myr");
        expect(nowValid.has_value() && std::abs(*nowValid - 500.0e6) < 1.0 && form.ageError.empty(),
               "Entering valid age clears ageError cleanly");

        // Resubmitting valid age fires onBuildWorld with exact (42, 500 Myr).
        const bool okSubmit = submitWorldForm(form, "42", "500 Myr", onBuild);
        expect(okSubmit && buildCalls == 1 && !form.open && builtSeed == 42ULL
                   && std::abs(builtAge - 500.0e6) < 1.0 && form.ageError.empty() && form.seedError.empty(),
               "Submitting corrected age '500 Myr' invokes onBuildWorld once with exact parsed age");

        // Empty seed is rejected cleanly (no silent fallback to previous seed) and clears on Randomize/edit.
        resetWorldForm(form, 42, 4.6e9, /*open=*/true);
        const bool emptySeedSubmit = submitWorldForm(form, "   ", "1 Gyr", onBuild);
        expect(!emptySeedSubmit && buildCalls == 1 && form.open
                   && !form.seedError.empty() && form.ageError.empty(),
               "Submitting blank seed rejects generation with visible seedError and no silent fallback");
        applyWorldFormSeed(form, 777);
        expect(form.seedError.empty() && form.stagedSeed == 777ULL,
               "Applying randomized seed clears seedError cleanly");

        // Clicking an age preset clears an active ageError cleanly.
        const bool outRangeSubmit = submitWorldForm(form, "777", "25 Gyr", onBuild);
        expect(!outRangeSubmit && buildCalls == 1 && !form.ageError.empty(),
               "Submitting out-of-range age '25 Gyr' rejects generation with visible ageError");
        applyWorldFormAgePreset(form, 100.0e6);
        expect(form.ageError.empty() && std::abs(form.stagedAgeYears - 100.0e6) < 1.0,
               "Selecting an age preset clears ageError cleanly");
    }
}

void testCheckpointCadenceAndSavedWorlds() {
    using namespace derivean::app;
    namespace fs = std::filesystem;

    // 1. Deterministic static ~20s compute-loss checkpoint cadence across early, mid, and late eras.
    const double expected[] = {
        10e6, 25e6, 50e6, 100e6, 150e6, 200e6, 300e6, 400e6, 500e6,
        550e6, 600e6, 650e6, 700e6, 750e6, 800e6, 850e6, 900e6, 950e6, 1000e6,
        1100e6, 1200e6, 1300e6,
    };
    double last = 0.0;
    for (double want : expected) {
        const double next = nextCheckpointAgeYears(last);
        expect(std::abs(next - want) < 1.0, "nextCheckpointAgeYears matches deterministic early/mid/late anchor");
        expect(!shouldSaveCheckpointAt(want - 0.5e6, last, 4.6e9),
               "shouldSaveCheckpointAt stays false before next anchor");
        expect(shouldSaveCheckpointAt(want, last, 4.6e9),
               "shouldSaveCheckpointAt fires at scheduled anchor");
        last = want;
    }
    expect(!shouldSaveCheckpointAt(499.5e6, 400e6, 500e6),
           "shouldSaveCheckpointAt avoids duplicate save immediately before final target age");

    // 2. CheckpointStore::listSavedWorlds() enumerates valid seeds/ages, skips corrupt/stale/truncated files,
    //    and LRU byte cap evicts least-recently-used entries cleanly.
    const fs::path testDir = fs::path(".out") / "test-saved-worlds-native";
    std::error_code ec;
    fs::remove_all(testDir, ec);

    const auto testSpec = derivean::grid::PlanetaryGridSpec::fromLevels(2, 2, 4);
    const auto s101_10 = derivean::planet::evolvePlanet(101, 10.0e6, testSpec);
    const auto s101_25 = derivean::planet::seekPlanet(s101_10, 25.0e6);
    const auto s202_10 = derivean::planet::evolvePlanet(202, 10.0e6, testSpec);

    {
        CheckpointStore store(testDir, 64);
        expect(store.save(s101_10), "save seed 101 @ 10 Myr");
        std::this_thread::sleep_for(std::chrono::milliseconds(15));
        expect(store.save(s101_25), "save seed 101 @ 25 Myr");
        std::this_thread::sleep_for(std::chrono::milliseconds(15));
        expect(store.save(s202_10), "save seed 202 @ 10 Myr");

        // Drop a truncated file and a stale-physics file into testDir; listSavedWorlds must skip both safely.
        {
            std::ofstream bad(testDir / "s999_g2-2-4_y10000000.drvc", std::ios::binary | std::ios::trunc);
            const char junk[32] = "DRVCtruncated";
            bad.write(junk, sizeof(junk));
        }
        {
            const auto stale = derivean::planet::serializePlanet(s202_10, derivean::planet::PhysicsModelVersion + 1);
            std::ofstream st(testDir / "s303_g2-2-4_y10000000.drvc", std::ios::binary | std::ios::trunc);
            st.write(reinterpret_cast<const char*>(stale.data()), static_cast<std::streamsize>(stale.size()));
        }

        const auto worlds = store.listSavedWorlds(testSpec);
        expect(worlds.size() == 2, "listSavedWorlds returns exactly the 2 valid saved seeds");
        if (worlds.size() == 2) {
            expect(worlds[0].seed == 202 && worlds[0].checkpointAges.size() == 1
                       && worlds[0].latestAgeYears == s202_10.time && worlds[0].totalBytes > 0,
                   "Most recently saved seed 202 appears first with exact age and byte count");
            expect(worlds[1].seed == 101 && worlds[1].checkpointAges.size() == 2
                       && worlds[1].earliestAgeYears == s101_10.time
                       && worlds[1].latestAgeYears == s101_25.time,
                   "Seed 101 aggregates both valid checkpoint ages sorted ascending");
        }
        expect(store.listSavedWorlds(derivean::planet::productionGridSpec()).empty(),
               "listSavedWorlds filters out mismatched PlanetaryGridSpec profiles");

        // Regression test (#9 Finding #8): corrupt the 25 Myr checkpoint payload IN PLACE with the EXACT same byte length,
        // plus drop a standalone same-length corrupted checkpoint for seed 404. Both pass header & file-size checks
        // and MUST be rejected by payload CRC32 integrity verification in listSavedWorlds() and findNearestPath().
        const fs::path path101_25 = store.findNearestPath(101, 30.0e6, testSpec);
        expect(!path101_25.empty(), "findNearestPath locates valid 25 Myr checkpoint prior to corruption");
        if (!path101_25.empty()) {
            std::vector<uint8_t> bytes;
            {
                std::ifstream in(path101_25, std::ios::binary | std::ios::ate);
                const auto sz = in.tellg();
                in.seekg(0, std::ios::beg);
                bytes.resize(size_t(sz));
                in.read(reinterpret_cast<char*>(bytes.data()), sz);
            }
            const size_t origSize = bytes.size();
            expect(origSize > derivean::planet::CheckpointHeaderBytes + 8,
                   "25 Myr checkpoint has non-trivial compressed payload");
            bytes[derivean::planet::CheckpointHeaderBytes + (origSize - derivean::planet::CheckpointHeaderBytes) / 2] ^= 0x5Au;
            {
                std::ofstream out(path101_25, std::ios::binary | std::ios::trunc);
                out.write(reinterpret_cast<const char*>(bytes.data()), std::streamsize(bytes.size()));
            }
            expect(fs::file_size(path101_25) == origSize, "corrupted payload keeps exact original byte length");

            // Standalone same-length corrupted file for seed 404.
            auto bad404 = derivean::planet::serializePlanet(s202_10);
            bad404[derivean::planet::CheckpointHeaderBytes + 4] ^= 0xA5u;
            {
                std::ofstream out(testDir / "s404_g2-2-4_y10000000.drvc", std::ios::binary | std::ios::trunc);
                out.write(reinterpret_cast<const char*>(bad404.data()), std::streamsize(bad404.size()));
            }

            const auto worldsAfter = store.listSavedWorlds(testSpec);
            expect(worldsAfter.size() == 2, "listSavedWorlds excludes standalone same-length corrupted checkpoint");
            bool found101Valid = false;
            for (const auto& w : worldsAfter) {
                if (w.seed == 101) {
                    found101Valid = (w.checkpointAges.size() == 1
                                     && w.latestAgeYears == s101_10.time
                                     && w.earliestAgeYears == s101_10.time);
                }
            }
            expect(found101Valid,
                   "listSavedWorlds rejects same-length corrupted 25 Myr payload and reports real latest valid age (10 Myr)");
            const fs::path nearestAfter = store.findNearestPath(101, 30.0e6, testSpec);
            const std::string wantAgeTag = "y" + std::to_string(static_cast<unsigned long long>(std::llround(s101_10.time))) + ".drvc";
            expect(!nearestAfter.empty() && nearestAfter != path101_25
                       && nearestAfter.filename().string().find(wantAgeTag) != std::string::npos,
                   "findNearestPath rejects same-length corrupted 25 Myr payload and falls back to valid 10 Myr file");
        }
    }

    // 3. LRU byte cap eviction: cap so any 2 checkpoints fit cleanly while 3 exceed the byte cap,
    //    and touching #1 via loadNearest makes #2 the LRU victim when #3 is saved.
    const fs::path lruDir = fs::path(".out") / "test-saved-worlds-lru";
    fs::remove_all(lruDir, ec);
    const uint64_t sz1 = derivean::planet::serializePlanet(s101_10).size();
    const uint64_t sz2 = derivean::planet::serializePlanet(s101_25).size();
    const uint64_t sz3 = derivean::planet::serializePlanet(s202_10).size();
    const uint64_t lruCap = std::max(sz1 + sz2, sz1 + sz3) + 16;
    expect(sz1 + sz2 + sz3 > lruCap, "3 checkpoints exceed LRU byte cap");
    {
        CheckpointStore lruStore(lruDir, 64, lruCap);
        expect(lruStore.save(s101_10), "LRU save #1 (seed 101 @ 10 Myr)");
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
        expect(lruStore.save(s101_25), "LRU save #2 (seed 101 @ 25 Myr)");
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
        // Touch #1 via loadNearest so #2 becomes the LRU victim when #3 arrives!
        const auto touched = lruStore.loadNearest(101, 15.0e6, nullptr, -1.0, testSpec);
        expect(touched != nullptr && touched->time == s101_10.time, "LRU loadNearest touches seed 101 @ 10 Myr");
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
        expect(lruStore.save(s202_10), "LRU save #3 (seed 202 @ 10 Myr) triggers byte-cap eviction");

        const auto remaining = lruStore.listSavedWorlds(testSpec);
        size_t totalCkpts = 0;
        uint64_t totalBytes = 0;
        bool kept101_10 = false;
        bool kept202_10 = false;
        for (const auto& w : remaining) {
            totalCkpts += w.checkpointAges.size();
            totalBytes += w.totalBytes;
            if (w.seed == 101 && w.checkpointAges.size() == 1 && w.checkpointAges[0] == s101_10.time) kept101_10 = true;
            if (w.seed == 202 && w.checkpointAges.size() == 1 && w.checkpointAges[0] == s202_10.time) kept202_10 = true;
        }
        expect(totalCkpts == 2 && totalBytes <= lruCap && kept101_10 && kept202_10,
               "LRU byte cap retains recently-loaded checkpoint and newest save while evicting least-recently-used");
    }
    fs::remove_all(testDir, ec);
    fs::remove_all(lruDir, ec);
}

void testClickToLandSpawnAccuracyAndLivePreview() {
    using namespace derivean::app;
    namespace fs = std::filesystem;

    const fs::path landDir = fs::path(".out") / "test-click-to-land-native";
    const fs::path liveDir = fs::path(".out") / "test-live-preview-native";
    std::error_code ec;
    fs::remove_all(landDir, ec);
    fs::remove_all(liveDir, ec);

    // 1. Seed a production-profile planet with distinct continents, ocean, and coastlines at 100 Myr.
    constexpr uint64_t kSeed = 779;
    constexpr double kAgeYears = 100.0e6;
    derivean::core::Workers pool(3);
    derivean::planet::Planet seeded = derivean::planet::evolveStandardPlanet(kSeed, 0.0, &pool);
    const auto& g = *seeded.grid;
    const size_t n = size_t(g.cells);
    seeded.time = kAgeYears;
    seeded.pendingYears = 0.0;
    seeded.nextStepYears = 0.0;
    seeded.state.magmaOceanClosed = true;
    seeded.climate.surfaceKelvin = 288.0;
    seeded.ocean.surfaceWater = 0.50 * seeded.ledger.waterInventory;
    seeded.ocean.marineCellM3.clear();
    seeded.ocean.oceanWet.clear();
    seeded.ocean.oceanMask.clear();
    seeded.hydrology.freshwaterCellM3.assign(n, 0.0);
    seeded.hydrology.freshwaterVolume = 0.0;
    seeded.crust.magmaShare.assign(n, 0.0f);
    seeded.lid.solidLid.assign(n, 70000.0f);
    seeded.topography.elevation.assign(n, -4200.0f);
    seeded.crust.felsic.assign(n, 0.0);
    seeded.crust.basalt.assign(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        const auto u = g.centre[i];
        // Two separated continents: NE hemisphere lobe and SW hemisphere lobe.
        const double lobeA = u.x * 0.75 + u.y * 0.45 + u.z * 0.48;
        const double lobeB = -u.x * 0.60 - u.y * 0.55 - u.z * 0.58;
        const double peak = std::max(lobeA, lobeB);
        const bool land = peak > 0.35;
        const double elev = land ? (400.0 + 3200.0 * (peak - 0.35)) : (-4200.0 + 1800.0 * std::max(0.0, peak + 0.4));
        seeded.topography.elevation[i] = float(elev);
        seeded.crust.basalt[i] = 7000.0 * g.area[i];
        seeded.crust.felsic[i] = land ? (34000.0 * g.area[i]) : 0.0;
        seeded.crust.basement[i] = land ? derivean::petrology::Basement::Craton : derivean::petrology::Basement::Oceanic;
    }
    derivean::planet::syncPlanetRotationClock(seeded);
    derivean::planet::publishPlanetSurface(seeded, &pool);

    // Pick 4 distinct target directions: 2 inland sites (opposite hemispheres) + 2 coastal sites.
    std::vector<std::pair<const char*, derivean::geometry::Vec3>> targets;
    auto findSite = [&](bool wantCoastal, bool wantNorthEast) -> std::optional<derivean::geometry::Vec3> {
        for (size_t i = 0; i < n; ++i) {
            if (seeded.ocean.oceanWet[i] != 0 || double(seeded.topography.elevation[i]) <= seeded.ocean.seaLevel + 40.0) continue;
            const auto u = g.centre[i];
            if (wantNorthEast && !(u.x > 0.25 && u.z > 0.20)) continue;
            if (!wantNorthEast && !(u.x < -0.25 && u.z < -0.20)) continue;
            bool hasWetNb = false;
            for (uint8_t k = 0; k < g.degree[i]; ++k) {
                if (seeded.ocean.oceanWet[size_t(g.neighbors[i][k])] != 0) { hasWetNb = true; break; }
            }
            if (hasWetNb == wantCoastal) return u;
        }
        return std::nullopt;
    };
    const auto landNE = findSite(/*wantCoastal=*/false, /*wantNorthEast=*/true);
    const auto landSW = findSite(/*wantCoastal=*/false, /*wantNorthEast=*/false);
    const auto coastNE = findSite(/*wantCoastal=*/true, /*wantNorthEast=*/true);
    const auto coastSW = findSite(/*wantCoastal=*/true, /*wantNorthEast=*/false);
    expect(landNE.has_value() && landSW.has_value() && coastNE.has_value() && coastSW.has_value(),
           "located distinct inland and coastal S^2 landing sites across both hemispheres");
    if (landNE) targets.emplace_back("NE inland", *landNE);
    if (landSW) targets.emplace_back("SW inland", *landSW);
    if (coastNE) targets.emplace_back("NE coast", *coastNE);
    if (coastSW) targets.emplace_back("SW coast", *coastSW);

    {
        CheckpointStore store(landDir, 8);
        expect(store.save(seeded), "saved production-profile land/coast checkpoint for click-to-land test");
    }

    auto waitUntilPhase = [](WorldLoader& loader, LoaderPhase want, int timeoutMs = 15000) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(timeoutMs);
        while (std::chrono::steady_clock::now() < deadline) {
            if (loader.phase() == want) return true;
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        return loader.phase() == want;
    };

    // 2. Drive the full project -> raycast -> WorldLoader::landAt -> LoadedWorld::game->anchor.up path
    //    across all 4 distinct inland & coastal sites.
    {
        WorldLoader loader(landDir, /*readDiskCache=*/true);
        constexpr float kAspect = 16.0f / 9.0f;
        for (size_t idx = 0; idx < targets.size(); ++idx) {
            const auto [label, targetDir] = targets[idx];
            loader.start(kSeed, kAgeYears, /*autoLand=*/false);
            expect(waitUntilPhase(loader, LoaderPhase::PausedOnGlobe),
                   "WorldLoader pauses on interactive globe from checkpoint");

            // Aim camera with an intentional off-center offset so raycast exercises full perspective math.
            derivean::render::GlobeView view{};
            view.yaw = float(std::atan2(targetDir.y, targetDir.x)) + 0.14f;
            view.pitch = std::clamp(float(std::asin(std::clamp(targetDir.z, -1.0, 1.0))) - 0.10f, -1.35f, 1.35f);
            view.distance = 2.6f;

            const auto projected = derivean::render::GlobeRenderer::project(targetDir, kAspect, view);
            expect(projected.visible, "target landing site projects visibly onto 3D globe");
            const auto clicked = derivean::render::GlobeRenderer::raycast(projected.normX, projected.normY, kAspect, view);
            expect(clicked.has_value(), "globe click raycast hits S^2 at projected site");
            if (!clicked) continue;

            expect(loader.landAt(*clicked), "WorldLoader::landAt accepts clicked S^2 direction from PausedOnGlobe");

            std::optional<WorldLoader::LoadedWorld> loaded;
            const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
            while (std::chrono::steady_clock::now() < deadline) {
                if ((loaded = loader.takeIfReady()).has_value()) break;
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
            }
            expect(loaded.has_value() && loaded->game != nullptr,
                   "WorldLoader completes click-to-land transition and produces Game");
            if (!loaded || !loaded->game) continue;

            const derivean::geometry::Vec3 spawnedDir = derivean::geometry::normalized(loaded->game->anchor.up);
            const derivean::geometry::Vec3 clickedUnit = derivean::geometry::normalized(*clicked);
            const double exactDot = derivean::geometry::dot(spawnedDir, clickedUnit);
            const double roundTripDot = derivean::geometry::dot(spawnedDir, targetDir);
            const auto col = derivean::planet::samplePlanetTerrain(loaded->game->nature.sphere, spawnedDir);
            const double minFeet = std::max(col.ground, derivean::terrain::waterSurface(col) - 1.3);
            expect(exactDot > 1.0 - 1e-12,
                   "Game spawn anchor.up matches WorldLoader::landAt(clickedDir) to 1e-12 on S^2");
            expect(roundTripDot > 1.0 - 1e-6,
                   "Full project -> raycast -> landAt -> spawn round-trip matches clicked land/coastal site");
            expect(std::isfinite(loaded->game->spawn[1]) && loaded->game->spawn[1] >= minFeet,
                   "Spawn vertical height sits cleanly on terrain/coastal surface without void drop");
            (void)label;
        }
        loader.cancel();
        loader.join();
    }

    // 3. Verify live mid-evolution buildPreviewGlobeMesh publication -> requestStop -> refined fullDetail -> landAt.
    {
        WorldLoader liveLoader(liveDir, /*readDiskCache=*/false);
        liveLoader.start(780, 10.0e6, /*autoLand=*/false);

        std::optional<LiveGlobeUpdate> preview;
        const auto previewDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(15);
        while (std::chrono::steady_clock::now() < previewDeadline) {
            if (auto upd = liveLoader.takeLiveGlobe()) {
                if (!upd->fullDetail) {
                    preview = std::move(upd);
                    break;
                }
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        expect(preview.has_value() && preview->planet != nullptr && !preview->fullDetail
                   && preview->mesh.elevations.size() == size_t(preview->planet->grid->cells),
               "WorldLoader streams 1:1 buildPreviewGlobeMesh update during live evolution");

        liveLoader.requestStop();
        expect(waitUntilPhase(liveLoader, LoaderPhase::PausedOnGlobe, 20000),
               "WorldLoader::requestStop finishes current committed step and enters PausedOnGlobe");

        std::optional<LiveGlobeUpdate> finalUpdate;
        if (auto upd = liveLoader.takeLiveGlobe()) finalUpdate = std::move(upd);
        expect(finalUpdate.has_value() && finalUpdate->fullDetail && preview.has_value()
                   && finalUpdate->mesh.elevations.size() > preview->mesh.elevations.size(),
               "Stopping live evolution publishes refined full-detail buildGlobeMesh");

        const derivean::geometry::Vec3 stopLandDir = derivean::geometry::normalized({0.35, -0.70, 0.62});
        expect(liveLoader.landAt(stopLandDir), "WorldLoader::landAt succeeds immediately after requestStop");
        std::optional<WorldLoader::LoadedWorld> stoppedWorld;
        const auto landDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
        while (std::chrono::steady_clock::now() < landDeadline) {
            if ((stoppedWorld = liveLoader.takeIfReady()).has_value()) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        expect(stoppedWorld.has_value() && stoppedWorld->game != nullptr
                   && derivean::geometry::dot(stoppedWorld->game->anchor.up, stopLandDir) > 1.0 - 1e-12,
               "Stop & Land spawns accurately at clicked S^2 direction");
        liveLoader.cancel();
        liveLoader.join();
    }

    fs::remove_all(landDir, ec);
    fs::remove_all(liveDir, ec);
}

void testCheckpointNearestPathAndLocator() {
    namespace fs = std::filesystem;
    std::error_code ec;
    const fs::path dir = fs::path(".out") / "test_mr8_nearest_ckpt";
    fs::remove_all(dir, ec);
    {
        derivean::app::CheckpointStore store(dir);
        const auto spec = derivean::planet::productionGridSpec();
        auto p1 = derivean::planet::evolvePlanet(77, 0.0, spec);
        expect(store.save(p1), "CheckpointStore saves seed 77 t=0 checkpoint");
        p1.time = 5.0e8;
        expect(store.save(p1), "CheckpointStore saves seed 77 t=500 Myr checkpoint");

        const fs::path found500 = store.findNearestPath(77, 1.0e9, spec);
        expect(!found500.empty() && found500.filename().string().find("y500000000") != std::string::npos,
               "findNearestPath selects newest checkpoint below maxAgeYears");
        const fs::path found0 = store.findNearestPath(77, 1.0e6, spec);
        expect(!found0.empty() && found0.filename().string().find("y0.drvc") != std::string::npos,
               "findNearestPath respects maxAgeYears ceiling");
        expect(store.findNearestPath(77, std::numeric_limits<double>::quiet_NaN(), spec).empty(),
               "findNearestPath rejects NaN maxAgeYears");
        expect(store.findNearestPath(999, 1.0e9, spec).empty(), "findNearestPath returns empty for unmatched seed");

        // Truncate the 500 Myr file after header and verify findNearestPath skips it cleanly.
        {
            std::vector<char> hdr(derivean::planet::CheckpointHeaderBytes);
            std::ifstream in(found500, std::ios::binary);
            in.read(hdr.data(), std::streamsize(hdr.size()));
            in.close();
            std::ofstream out(found500, std::ios::binary | std::ios::trunc);
            out.write(hdr.data(), std::streamsize(hdr.size()));
        }
        const fs::path afterTrunc = store.findNearestPath(77, 1.0e9, spec);
        expect(!afterTrunc.empty() && afterTrunc.filename().string().find("y0.drvc") != std::string::npos,
               "findNearestPath skips truncated checkpoint and falls back to valid earlier file");

        // End-to-end UI locator round-trip: older checkpoint (t=0) + target age (1e7 yr) + high-precision lat/lon.
        const double targetAge = 1.0e7;
        const double targetLat = 12.3456789;
        const double targetLon = -45.6789123;
        const std::string cmd = derivean::app::formatDiagnosticLocator(77, targetAge, targetLat, targetLon, afterTrunc.string());
        expect(cmd.find("--checkpoint \"") != std::string::npos && cmd.find("--age ") != std::string::npos
                   && cmd.find("--at 12.34567890,-45.67891230") != std::string::npos,
               "formatDiagnosticLocator emits --checkpoint, --age, and 1e-8 deg --at precision");
        const auto q1 = cmd.find('"');
        const auto q2 = (q1 != std::string::npos) ? cmd.find('"', q1 + 1) : std::string::npos;
        const auto agePos = cmd.find("--age ");
        const auto atPos = cmd.find("--at ");
        expect(q1 != std::string::npos && q2 != std::string::npos && agePos != std::string::npos && atPos != std::string::npos,
               "locator command contains parseable checkpoint, age, and at arguments");
        const std::string parsedPath = cmd.substr(q1 + 1, q2 - q1 - 1);
        const double parsedAge = std::stod(cmd.substr(agePos + 6));
        const std::string atStr = cmd.substr(atPos + 5, cmd.find(' ', atPos + 5) - (atPos + 5));
        const auto comma = atStr.find(',');
        const double parsedLat = std::stod(atStr.substr(0, comma));
        const double parsedLon = std::stod(atStr.substr(comma + 1));
        expect(std::abs(parsedLat - targetLat) <= 1e-7 && std::abs(parsedLon - targetLon) <= 1e-7,
               "parsed --at preserves sub-meter coordinate accuracy");
        expect(std::abs(parsedAge - targetAge) <= 1.0, "parsed --age preserves exact target age");

        // Load older checkpoint from parsed path and advance to parsed --age via public seekPlanet.
        std::ifstream ckIn(parsedPath, std::ios::binary | std::ios::ate);
        expect(ckIn.good(), "parsed checkpoint path opens cleanly");
        const std::streamoff ckSize = ckIn.tellg();
        ckIn.seekg(0, std::ios::beg);
        std::vector<uint8_t> ckBytes(size_t(ckSize > 0 ? ckSize : 0));
        ckIn.read(reinterpret_cast<char*>(ckBytes.data()), ckSize);
        auto loaded = derivean::planet::deserializePlanet(ckBytes);
        expect(loaded.has_value() && loaded->time == 0.0, "parsed checkpoint deserializes older t=0 planet");
        const auto advanced = derivean::planet::seekPlanet(*loaded, parsedAge);
        expect(advanced.time > 0.0 && advanced.time <= parsedAge + 1.0 && (parsedAge - advanced.time) < 5.0e6,
               "advancing loaded checkpoint to locator --age reaches target epoch rather than staying at checkpoint age");

        const std::string noCkpt = derivean::app::formatDiagnosticLocator(77, targetAge, targetLat, targetLon, {});
        expect(noCkpt.find("--seed 77 --age ") != std::string::npos && noCkpt.find("--checkpoint") == std::string::npos,
               "formatDiagnosticLocator falls back to --seed + --age when no checkpoint exists");
    }

    // Explicit Resume fallback notice: when Resume targets an age whose checkpoint is corrupted/missing
    // and falls back to an older valid checkpoint (or fresh 0 yr start), WorldLoader exposes statusNotice.
    {
        const fs::path noticeDir = fs::path(".out") / "test_resume_fallback_notice";
        fs::remove_all(noticeDir, ec);
        derivean::core::Workers pool(3);
        const auto spec = derivean::planet::productionGridSpec();
        auto p0 = derivean::planet::evolvePlanet(781, 0.0, spec, &pool);
        p0.time = 5.0e6;
        derivean::app::CheckpointStore store(noticeDir, 8);
        expect(store.save(p0), "saved valid 5 Myr fallback checkpoint for explicit Resume test");
        p0.time = 10.0e6;
        auto corrupt10 = derivean::planet::serializePlanet(p0);
        corrupt10[derivean::planet::CheckpointHeaderBytes + 8] ^= 0xFFu;
        {
            std::ofstream out(noticeDir / "s781_g2-5-7_y10000000.drvc", std::ios::binary | std::ios::trunc);
            out.write(reinterpret_cast<const char*>(corrupt10.data()), std::streamsize(corrupt10.size()));
        }

        // Fallback to older valid 5 Myr checkpoint on explicit Resume to 10 Myr.
        {
            derivean::app::WorldLoader loader(noticeDir, /*readDiskCache=*/true);
            loader.start(781, 10.0e6, /*autoLand=*/false, /*forceReadDiskCache=*/true);
            const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(15);
            std::string seenNotice;
            while (std::chrono::steady_clock::now() < deadline) {
                const auto prog = loader.progress();
                if (!prog.statusNotice.empty()) { seenNotice = prog.statusNotice; break; }
                if (prog.phase == derivean::app::LoaderPhase::PausedOnGlobe) break;
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
            }
            loader.cancel();
            loader.join();
            expect(!seenNotice.empty() && seenNotice.find("5.0 Myr") != std::string::npos,
                   "Explicit Resume fallback to older valid checkpoint exposes user-visible resumed-age statusNotice");
        }

        // Fallback to fresh 0 yr start when no valid checkpoint exists for seed 782.
        {
            derivean::app::WorldLoader loader(noticeDir, /*readDiskCache=*/true);
            loader.start(782, 10.0e6, /*autoLand=*/false, /*forceReadDiskCache=*/true);
            const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(15);
            std::string seenNotice;
            while (std::chrono::steady_clock::now() < deadline) {
                const auto prog = loader.progress();
                if (!prog.statusNotice.empty()) { seenNotice = prog.statusNotice; break; }
                if (prog.phase == derivean::app::LoaderPhase::PausedOnGlobe) break;
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
            }
            loader.cancel();
            loader.join();
            expect(!seenNotice.empty() && seenNotice.find("0 yr") != std::string::npos,
                   "Explicit Resume fallback to fresh start exposes user-visible 0 yr statusNotice");
        }
        fs::remove_all(noticeDir, ec);
    }
    derivean::app::InputState inMenu{};
    inMenu.menuOpen = true;
    SDL_Event ev{};
    ev.type = SDL_EVENT_KEY_DOWN;
    ev.key.key = SDLK_F8;
    ev.key.repeat = false;
    derivean::app::handleInputEvent(inMenu, ev, nullptr, false, true, false, true);
    expect(!inMenu.copyLocatorRequested, "F8 hotkey is ignored while startup/pause menu is open");

    derivean::app::InputState inPlay{};
    inPlay.menuOpen = false;
    derivean::app::handleInputEvent(inPlay, ev, nullptr, false, true, false, true);
    expect(inPlay.copyLocatorRequested, "F8 hotkey triggers diagnostic locator clipboard copy when active");
    fs::remove_all(dir, ec);
}

} // namespace

int main() {
    testEmbeddedResources();
    testGregorianCalendar();
    testPackAndShiftFaces();
    testGlobeRaycast();
    testPolarParallelTransport();
    testAudioResourcesAndCodec();
    testAcousticPhysics();
    testAudioEngineSynthesis();
    testCelestialFx();
    testStormLightningFx();
    testInspectorAndEpochs();
    testGlobePointerOwnership();
    testDoubleSpaceFlight();
    testCheckpointStoreAndGlobeLanding();
    testTsunamiWaterline();
    testLavaLight();
    testAsyncGameRetryCausality();
    testStartupMenuAndNoLiveSpeedUp();
    testCheckpointCadenceAndSavedWorlds();
    testClickToLandSpawnAccuracyAndLivePreview();
    testCheckpointNearestPathAndLocator();
    if (gFailures == 0) {
        std::printf("All DeRivean native C++20 tests PASSED (21 suites, 0 failures).\n");
        return 0;
    }
    std::fprintf(stderr, "%d test assertions FAILED.\n", gFailures);
    return 1;
}
