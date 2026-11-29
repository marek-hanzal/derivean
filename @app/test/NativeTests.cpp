#include "calendar/type/Clock.hpp"
#include "codec/fn/OpusDecode.hpp"
#include "cubes/type/CubeBatch.hpp"
#include "game/fn/MaterialExplain.hpp"
#include "input/type/InputState.hpp"
#include "map/service/GlobeRenderer.hpp"
#include "physics/fn/Acoustics.hpp"
#include "resource/fn/AppResources.hpp"
#include "resource/fn/AudioResources.hpp"
#include "resource/fn/Resources.hpp"
#include "scene/fn/FrameToAcoustics.hpp"
#include "service/AudioEngine.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "ui/fn/GlobeGeologySummary.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string_view>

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
        "shader/terrain/Cube.vert", "shader/terrain/Cube.frag",
        "shader/terrain/Shadow.vert", "shader/terrain/Shadow.frag",
        "shader/water/Water.vert", "shader/water/Water.frag",
        "shader/clouds/Clouds.vert", "shader/clouds/Clouds.frag",
        "shader/post/Fog.vert", "shader/post/Fog.frag",
        "shader/fx/WeatherFx.vert", "shader/fx/WeatherFx.frag",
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

void testDoubleSpaceFlightAndInspector() {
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

    // Rapid double-Space within 280 ms toggles flight and resets tap timer.
    sendKey(SDLK_SPACE, 2550);
    expect(in.queuedFlyToggle && !in.queuedJump, "Double-Space within 280 ms toggles flight");
    in.queuedFlyToggle = false;

    // Pressing I toggles the Geology Inspector panel.
    expect(!in.showInspector, "Geology Inspector starts closed");
    sendKey(SDLK_I, 3000);
    expect(in.showInspector, "I key opens Geology Inspector");
    sendKey(SDLK_I, 3200);
    expect(!in.showInspector, "I key closes Geology Inspector");

    // In Globe mode, F still toggles Unlit.
    in.globeOpen = true;
    sendKey(SDLK_F, 3500);
    expect(in.globeView.unlit && !in.queuedFlyToggle, "F key toggles Globe Unlit without toggling flight");
}

void testGeologyLandmarksAndProvenance() {
    const derivean::sim::SphereWorld world = derivean::sim::makeSphereWorld(42, 4.6e9, 4, 21);
    const auto digest = derivean::app::analyzeGlobalGeology(world.planet);
    expect(digest.seed == 42 && digest.ageMa > 4500.0, "Geology digest records seed and planet age");
    expect(digest.oceanPct > 10.0f && digest.oceanPct < 95.0f, "Mature planet has realistic ocean share");
    expect(!digest.landmarks.empty(), "Geology digest discovers landmarks on mature planet");

    const derivean::sim::Vec3 spawnDir = derivean::sim::findSphereSpawn(world);
    const derivean::sim::TangentAnchor anchor = derivean::sim::anchorAt(spawnDir);
    const derivean::GeologyReport rep = derivean::explainPointGeology(world, anchor, {0.0, 100.0, 0.0});
    expect(!rep.materialName.empty() && !rep.whyHere.empty() && !rep.bedrockName.empty(),
           "explainPointGeology produces non-empty material provenance explanation");
    expect(rep.planetAgeMa > 4500.0, "explainPointGeology reports planet age in Ma");

    // Young Hadean world (0 Ma) reports molten/primordial explanation.
    const derivean::sim::SphereWorld hadean = derivean::sim::makeSphereWorld(42, 0.0, 4, 21);
    const derivean::GeologyReport hRep = derivean::explainPointGeology(hadean, anchor, {0.0, 100.0, 0.0});
    expect(hRep.planetAgeMa < 1.0 && !hRep.whyHere.empty(),
           "explainPointGeology works cleanly at 0 Ma Hadean age");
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
    testDoubleSpaceFlightAndInspector();
    testGeologyLandmarksAndProvenance();
    if (gFailures == 0) {
        std::printf("All DeRivean native C++20 tests PASSED (10 suites, 0 failures).\n");
        return 0;
    }
    std::fprintf(stderr, "%d test assertions FAILED.\n", gFailures);
    return 1;
}
