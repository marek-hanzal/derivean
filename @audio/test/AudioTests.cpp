// Cohesive standalone @audio unit test binary covering embedded Opus codec, ISO 9613-1/Maekawa/Binaural/CanyonReverb
// acoustics, scene interpretation, 3D traveling thunder, real sample foley, dunes, and Wave 3 storm/polar physics (~468 lines).
#include "codec/fn/OpusDecode.hpp"
#include "dsp/type/BinauralPanner.hpp"
#include "dsp/type/CanyonReverb.hpp"
#include "dsp/type/GranularAcoustics.hpp"
#include "dsp/type/LiquidPhysics.hpp"
#include "physics/fn/Acoustics.hpp"
#include "resource/fn/AudioResources.hpp"
#include "scene/fn/FrameToAcoustics.hpp"
#include "scene/fn/MaterialFoley.hpp"
#include "service/AudioEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {

int gFailures = 0;

void expect(bool cond, const char* msg) {
    if (!cond) {
        std::fprintf(stderr, "FAIL: %s\n", msg);
        ++gFailures;
    }
}

void testOpusResourcesAndDecode() {
    using namespace derivean::audio;
    expect(embeddedAudioCount() == SoundCount, "all 47 CC0/PD Opus assets embedded");
    SampleBank bank{};
    expect(loadEmbeddedSampleBank(bank), "all 47 embedded Opus assets decode cleanly");
    expect(bank.loadedCount == SoundCount, "SampleBank loadedCount == SoundCount");
    for (size_t i = 0; i < SoundCount; ++i) {
        expect(bank.clips[i].sampleRate == 48000 && bank.clips[i].durationSec() > 0.25,
               SoundResourceKeys[i].data());
    }
    // Verify rain_light.opus is an ultra-smooth drop-impact-free bed (crest <= 15.5 dB).
    const AudioClip& rainLight = bank.get(SoundId::RainLight);
    double sumSq = 0.0;
    int16_t maxAbs = 0;
    for (int16_t s : rainLight.samples) {
        const double v = double(s);
        sumSq += v * v;
        maxAbs = std::max<int16_t>(maxAbs, s == -32768 ? 32767 : int16_t(std::abs(int(s))));
    }
    const double rms = std::sqrt(sumSq / std::max<size_t>(1, rainLight.samples.size()));
    const double crestDb = 20.0 * std::log10(double(maxAbs) / std::max(rms, 1.0));
    expect(crestDb <= 15.5, "rain_light.opus crest factor <= 15.5 dB (zero discrete droplet impacts)");
}

void testIso9613MaekawaAndBinaural() {
    using namespace derivean::audio;
    // Cramer (1993) speed of sound
    const double c20 = speedOfSound(20.0, 0.5);
    expect(c20 > 343.0 && c20 < 345.0, "speedOfSound(20C, 50% RH) near 343.8 m/s");
    expect(speedOfSound(-20.0, 0.2) < c20, "colder air lowers speed of sound");

    // Exact ISO 9613-1:1993 verification against standard reference (20 C, 50% RH, 101.325 kPa):
    // 1 kHz ~= 0.00466 dB/m, 4 kHz ~= 0.0298 dB/m, 8 kHz ~= 0.104 dB/m.
    const double a1k = iso9613AlphaDbPerMeter(1000.0, 0.5, 20.0, 101325.0);
    const double a4k = iso9613AlphaDbPerMeter(4000.0, 0.5, 20.0, 101325.0);
    const double a8k = iso9613AlphaDbPerMeter(8000.0, 0.5, 20.0, 101325.0);
    const double a16kSea = iso9613AlphaDbPerMeter(16000.0, 0.05, -20.0, 101325.0);
    const double a16kAlt = iso9613AlphaDbPerMeter(16000.0, 0.05, -20.0, 50000.0);
    expect(a1k > 0.0042 && a1k < 0.0052, "ISO 9613-1 alpha(1 kHz, 20C, 50% RH) matches standard ~0.00466 dB/m");
    expect(a4k > 0.027 && a4k < 0.033, "ISO 9613-1 alpha(4 kHz, 20C, 50% RH) matches standard ~0.0298 dB/m");
    expect(a8k > 0.095 && a8k < 0.115, "ISO 9613-1 alpha(8 kHz, 20C, 50% RH) matches standard ~0.104 dB/m");
    expect(a16kAlt > a16kSea * 1.15, "ISO 9613-1 cold dry high-altitude classical absorption rises as pressure drops");

    const float fcNear = airAbsorptionCutoffHz(100.0, 0.5, 20.0, 101325.0);
    const float fcFar = airAbsorptionCutoffHz(3000.0, 0.5, 20.0, 101325.0);
    const float fcDry = airAbsorptionCutoffHz(3000.0, 0.1, 20.0, 101325.0);
    expect(fcNear > fcFar && fcFar > 200.0f, "ISO 9613-1 distance attenuation lowers cutoff");
    expect(fcDry < fcFar, "ISO 9613-1 drier air absorbs treble more strongly");

    // Maekawa (1968) terrain barrier diffraction: smooth at tiny deltas, shadows treble behind cliffs.
    expect(maekawaBarrierCutoffHz(0.0, 343.0) > 18000.0f, "no barrier = full bandwidth");
    expect(maekawaBarrierCutoffHz(0.005, 343.0) > 10000.0f, "tiny barrier delta transitions smoothly without step");
    expect(maekawaBarrierCutoffHz(4.0, 343.0) < 500.0f && maekawaBarrierGain(4.0, 343.0) < 0.7f,
           "Maekawa cliff barrier shadows treble while preserving low rumble");

    // Minnaert (1933) / van den Doel (2005) 1 mm bubble: f_M ~= 3260 Hz, d ~= 357.7 s^-1, noticeable upward chirp!
    LiquidPhysics::Bubble b{};
    b.spawn(1.0f, 0.2f, 0.0f, 48000.0f, 0.14f);
    expect(std::abs(b.freqHz - 3260.0f) < 10.0f, "Minnaert 1 mm bubble frequency ~= 3260 Hz");
    const float expectedDecay = std::exp(-357.7f / 48000.0f);
    expect(std::abs(b.decayPerSample - expectedDecay) < 0.0005f, "van den Doel SI damping rate ~= 357.7 s^-1");
    const float fStart = b.freqHz;
    for (int i = 0; i < 134; ++i) { // ~1 decay time (2.8 ms)
        float l = 0.0f, r = 0.0f;
        b.renderSample(6.2831853f / 48000.0f, 1.0f / 48000.0f, l, r);
    }
    expect(b.freqHz > fStart * 1.10f, "van den Doel bubble exhibits audible >10% upward pitch chirp over 1/d");

    // Brown & Duda (1998) head-shadow + Woodworth (1938) ITD
    BinauralHead head{};
    head.configure(1.2f, 48000.0f, 1.0f, 343.0f, true);
    float energyL = 0.0f, energyR = 0.0f;
    int firstR = -1, firstL = -1;
    for (int i = 0; i < 64; ++i) {
        float l = 0.0f, r = 0.0f;
        head.processMonoAdd(i == 0 ? 1.0f : 0.0f, 1.0f, l, r);
        energyL += l * l;
        energyR += r * r;
        if (firstR < 0 && std::abs(r) > 0.05f) firstR = i;
        if (firstL < 0 && std::abs(l) > 0.05f) firstL = i;
    }
    expect(energyR > energyL * 1.4f, "Brown & Duda head-shadow boosts ipsilateral ear");
    expect(firstR >= 0 && firstL > firstR, "Woodworth ITD delays contralateral ear");

    // CanyonReverb physical round-trip delay scaling: 5 m cave echoes at ~29 ms; 85 m valley has ZERO 53 ms hallway echo!
    auto measureFirstEchoMs = [](float wallDistM) -> float {
        CanyonReverb rev{};
        rev.init();
        constexpr size_t N = 28800; // 600 ms at 48 kHz
        std::vector<float> send(N * 2, 0.0f), out(N * 2, 0.0f);
        send[0] = 1.0f; send[1] = 1.0f;
        rev.processSendAdd(send.data(), out.data(), N, 0.30f, wallDistM, 343.0f, 0.50f, 0.35f, 48000.0f, 1.0f);
        for (size_t i = 100; i < N; ++i) {
            if (std::abs(out[i * 2]) > 0.005f) return float(i) / 48.0f;
        }
        return -1.0f;
    };
    const float caveEchoMs = measureFirstEchoMs(5.0f);
    const float valleyEchoMs = measureFirstEchoMs(85.0f);
    expect(caveEchoMs > 25.0f && caveEchoMs < 35.0f, "5 m stone cave first echo arrives at ~29 ms (2*5/343)");
    expect(valleyEchoMs > 300.0f, "85 m wide valley has ZERO early 53 ms hallway echo (first reflection > 300 ms)");
}

void testVolcanicArrival() {
    using namespace derivean::audio;
    AudioEngine engine;
    expect(engine.init(false), "volcanic audio fixture loads the embedded pressure recordings");
    derivean::Frame frame{};
    frame.eye = {0.0, 10.0, 0.0};
    frame.weather.pressure = 101325.0;
    const ListenerPose listener{frame.eye, 0.0f, 0.0f};
    std::array<float, 1024> pcm{};

    engine.update(&frame, listener, 1.0f / 60.0f, false);
    for (int block = 0; block < 20; ++block) engine.renderBlock(pcm.data(), pcm.size() / 2);
    expect(engine.stats().activeOneShots == 0, "the listener has no volcanic sound before the wave arrives");

    frame.volcanicBlast = derivean::VolcanicBlastArrival{{300.0, 10.0, -100.0}, 80.0, 343.0, 3};
    engine.update(&frame, listener, 1.0f / 60.0f, false);
    frame.volcanicBlast.reset();
    engine.renderBlock(pcm.data(), pcm.size() / 2);
    expect(engine.stats().activeOneShots == 1 && engine.stats().pendingThunders == 0,
           "the arrival starts one spatial voice on the first audio block");
    float peak = engine.stats().peakLevel;
    for (int block = 0; block < 16; ++block) {
        engine.renderBlock(pcm.data(), pcm.size() / 2);
        peak = std::max(peak, engine.stats().peakLevel);
    }
    expect(peak > 0.02f && peak <= 1.0f, "the volcanic onset produces audible PCM in its first 200 ms");
}

void testSceneAcousticsAndSynthesis() {
    using namespace derivean::audio;
    AudioEngine engine;
    expect(engine.init(false), "headless AudioEngine init succeeds");

    derivean::Frame f{};
    f.eye = {0.0, 2.0, 0.0};
    f.ground = 0.2;
    f.waterLevel = 0.0;
    f.waves.seaLevel = 0.0;
    f.waves.significantHeight = 2.4;
    f.weather.temperature = 20.0;
    f.weather.humidity = 0.7;
    f.weather.pressure = 101325.0;
    f.weather.rain = 12.0;
    f.weather.windX = 14.0;
    const ListenerPose pose{f.eye, 0.0f, 0.0f};

    // Beach proximity & Maekawa headland diffraction
    derivean::Frame beach = f;
    beach.waterLevel = std::nullopt;
    beach.acoustics.oceanDistance = 6.0;
    beach.acoustics.oceanDirX = 1.0;
    const AcousticSnapshot beachSnap = interpretFrame(beach, pose, 0.85f, false, false);
    expect(beachSnap.oceanWavesGain + beachSnap.oceanBeachGain + beachSnap.oceanCliffGain > 0.25f,
           "beach continuously hears ocean surf");
    expect(beachSnap.oceanAzimuthRad > 0.5f && beachSnap.oceanBinauralWidth > 0.1f,
           "ocean steers binaurally toward East");

    derivean::Frame behindCliff = beach;
    behindCliff.acoustics.oceanBarrierDelta = 5.0;
    const AcousticSnapshot cliffSnap = interpretFrame(behindCliff, pose, 0.85f, false, false);
    expect(cliffSnap.oceanCutoffHz < beachSnap.oceanCutoffHz * 0.5f,
           "Maekawa cliff diffraction lowers surf cutoff behind ridge");

    // Granite canyon vs snow-blanketed canyon (Delany-Bazley 1970 winter snow hush)
    derivean::Frame openRain = f;
    openRain.acoustics.overheadShelter = 0.0;
    const AcousticSnapshot openRainSnap = interpretFrame(openRain, pose, 0.85f, false, false);
    expect(openRainSnap.waterDropsGain == 0.0f && openRainSnap.dripBubbleRate == 0.0f,
           "open-air rain never triggers isolated overhang droplet impacts");

    // Wide 160 m open valley (wallDistance = 85 m, open sky) must NOT produce hallway reverb or ambient comb-filtering!
    derivean::Frame wideValley = f;
    wideValley.acoustics.canyonEnclosure = 0.70;
    wideValley.acoustics.wallDistance = 85.0;
    wideValley.acoustics.overheadShelter = 0.0;
    wideValley.acoustics.groundAbsorption = 0.34;
    const AcousticSnapshot valleySnap = interpretFrame(wideValley, pose, 0.85f, false, false);
    expect(valleySnap.reverbWet < 0.04f && valleySnap.reverbAmbientSend == 0.0f && valleySnap.reverbWallDistM > 80.0f,
           "wide 160 m open valley stays dry for footsteps with zero ambient FDN comb-filtering");

    derivean::Frame graniteCanyon = f;
    graniteCanyon.acoustics.canyonEnclosure = 0.85;
    graniteCanyon.acoustics.wallDistance = 6.0;
    graniteCanyon.acoustics.overheadShelter = 0.96;
    graniteCanyon.acoustics.groundAbsorption = 0.04;
    const AcousticSnapshot graniteSnap = interpretFrame(graniteCanyon, pose, 0.85f, false, false);
    derivean::Frame snowCanyon = graniteCanyon;
    snowCanyon.weather.snowpack = 40.0;
    const AcousticSnapshot snowSnap = interpretFrame(snowCanyon, pose, 0.85f, false, false);
    expect(graniteSnap.reverbWet > 0.20f && snowSnap.reverbWet < graniteSnap.reverbWet * 0.6f,
           "Delany-Bazley snowpack hushes stone cave reverb");
    expect(graniteSnap.dripBubbleRate > 0.25f && graniteSnap.rainCutoffHz < 2200.0f,
           "deep cave roof muffles rain and spawns subtle overhang drips");

    // Nystuen (1986) underwater rain in open sea vs submerged sea cave (overhead shelter suppresses rain shimmer)
    derivean::Frame dive = f;
    dive.eye = {0.0, -0.5, 0.0};
    const AcousticSnapshot diveSnap = interpretFrame(dive, {dive.eye, 0.0f, 0.0f}, 0.85f, false, false);
    expect(diveSnap.underwater && diveSnap.underwaterRainGain > 0.2f,
           "diving during rain engages Nystuen 14-15 kHz underwater rain shimmer");
    derivean::Frame seaCave = dive;
    seaCave.acoustics.overheadShelter = 1.0;
    const AcousticSnapshot caveSnap = interpretFrame(seaCave, {seaCave.eye, 0.0f, 0.0f}, 0.85f, false, false);
    expect(caveSnap.underwaterRainGain < diveSnap.underwaterRainGain * 0.2f,
           "submerged sea cave suppresses overhead Nystuen rain shimmer");

    // Dry planet (seaLevel = -1e5, pressure = 101.3 kPa) still has full wind and Aeolian tones (B2)!
    derivean::Frame dryPlanet{};
    dryPlanet.eye = {0.0, 200.0, 0.0};
    dryPlanet.ground = 198.0;
    dryPlanet.waves.seaLevel = -1e5;
    dryPlanet.weather.pressure = 101325.0;
    dryPlanet.weather.windX = 16.0;
    const AcousticSnapshot dryPlanetSnap = interpretFrame(dryPlanet, {dryPlanet.eye, 0.0f, 0.0f}, 0.85f, false, false);
    expect(dryPlanetSnap.procWindGain > 0.15f && dryPlanetSnap.windSampleGain > 0.10f,
           "dry desert planet (seaLevel=-1e5) preserves full atmospheric wind");

    // Small surrounded island (zero directional coherence) centers ocean immersion instead of hard-panning East.
    derivean::Frame island = beach;
    island.acoustics.oceanDirX = 0.0;
    island.acoustics.oceanDirZ = 0.0;
    const AcousticSnapshot islandSnap = interpretFrame(island, pose, 0.85f, false, false);
    expect(islandSnap.oceanBinauralWidth == 0.0f, "surrounded island centers ocean binaural width");

    // Full offline DSP synthesis including Kaimal wind, Strouhal Aeolian canyon, Minnaert splash burst & binaural thunder
    engine.update(&graniteCanyon, pose, 0.016f, false);
    engine.triggerSplash({8.0, 0.0, 0.0}, 0.9f, true);
    engine.triggerLightning({{344.0, 0.0, 0.0}, {1200.0, 2600.0, -800.0}, 1.0f, false, 0x12345u});
    for (int i = 0; i < 6; ++i) engine.update(&graniteCanyon, pose, 0.2f, false);

    std::vector<float> pcm(512 * 2, 0.0f);
    float peak = 0.0f;
    bool allFinite = true;
    for (int b = 0; b < 24; ++b) {
        engine.renderBlock(pcm.data(), 512);
        for (float v : pcm) {
            if (!std::isfinite(v)) allFinite = false;
            peak = std::max(peak, std::abs(v));
        }
    }
    expect(allFinite && peak > 0.02f && peak <= 1.0f, "full physics DSP renders finite bounded stereo PCM");
    engine.destroy();
}

void testWave2TravelingThunderFoleyAndDunes() {
    using namespace derivean::audio;
    // 1. 3D multi-segment "traveling" thunder along a slanted bolt sweeps arrival time and stereo azimuth.
    std::vector<PendingThunder> q;
    uint32_t rng = 0x5150u;
    const derivean::LightningBolt bolt{{-350.0, 0.0, -500.0}, {1400.0, 2800.0, -500.0}, 1.1f, false, 0xA1B2C3u};
    enqueuePhysicalThunder(q, bolt, {0.0, 2.0, 0.0}, 20.0, 0.55, 101325.0, rng);
    expect(q.size() >= 4 && q.size() <= 6, "3D slanted lightning bolt decomposes into 4..6 traveling segments");
    double minT = 1e9, maxT = 0.0;
    float minAz = 10.0f, maxAz = -10.0f;
    for (const auto& pt : q) {
        minT = std::min(minT, pt.delayRemainingSec);
        maxT = std::max(maxT, pt.delayRemainingSec);
        const float az = spatialAzimuthRad({0.0, 2.0, 0.0}, 0.0f, pt.sourcePos);
        minAz = std::min(minAz, az);
        maxAz = std::max(maxAz, az);
    }
    expect(maxT > minT + 2.0, "traveling thunder segments span > 2 s from closest strike to cloud top");
    expect(minAz < -0.25f && maxAz > 0.35f, "slanted bolt thunder sweeps binaurally from left to right across sky");

    // 2. Real CC0 sample-based physical foley mapping across all 43 materials + non-repeating selector.
    const MaterialFoleySpec granite = foleySpecForMaterial(derivean::Material::Granite);
    const MaterialFoleySpec ice = foleySpecForMaterial(derivean::Material::Ice);
    const MaterialFoleySpec sand = foleySpecForMaterial(derivean::Material::Sand);
    const MaterialFoleySpec snow = foleySpecForMaterial(derivean::Material::Snow);
    const MaterialFoleySpec water = foleySpecForMaterial(derivean::Material::Water);
    expect(granite.surface == FoleySurface::Rock && granite.brightnessHz > sand.brightnessHz,
           "Granite maps to crisp Rock recordings brighter than loose Sand");
    expect(ice.surface == FoleySurface::Rock && ice.pitchScale > granite.pitchScale,
           "Ice maps to crisp higher-pitched hard-surface recordings");
    expect(sand.surface == FoleySurface::Dirt && snow.surface == FoleySurface::Snow,
           "Sand maps to Dirt/Gravel recordings and Snow maps to crunchy Snow recordings");
    expect(foleySpecForMaterial(derivean::Material::Soil).surface == FoleySurface::Dirt
           && foleySpecForMaterial(derivean::Material::Clay).surface == FoleySurface::Dirt
           && foleySpecForMaterial(derivean::Material::Moss).surface == FoleySurface::Dirt
           && foleySpecForMaterial(derivean::Material::Leaf).surface == FoleySurface::Dirt,
           "Soil, Clay, Moss, and Leaf map to soft Dirt/earth recordings instead of Rock");
    expect(water.surface == FoleySurface::Liquid, "Liquids route to splash physics instead of stone foley");
    SoundId prevStep = SoundId::Count;
    bool anyRepeat = false;
    for (int k = 0; k < 16; ++k) {
        const SoundId prev = prevStep;
        const SoundId cur = selectFoleyClip(FoleyAction::Step, FoleySurface::Rock, rng, prevStep);
        if (cur == prev) anyRepeat = true;
    }
    expect(!anyRepeat, "consecutive footsteps never repeat the same CC0 recording twice in a row");

    // 3. Song of the Dunes (Douady et al. 2006): dry warm desert avalanche sings; wet/cold snow suppresses song.
    derivean::Frame desert{};
    desert.eye = {0.0, 2.0, 0.0};
    desert.ground = 0.0;
    desert.waves.seaLevel = -1e5;
    desert.weather.temperature = 32.0;
    desert.weather.humidity = 0.18;
    desert.weather.rain = 0.0;
    desert.sandAirborne = 85;
    const ListenerPose pose{desert.eye, 0.0f, 0.0f};
    const AcousticSnapshot dryDune = interpretFrame(desert, pose, 0.85f, false, false);
    expect(dryDune.sandSlideGain > 0.15f && dryDune.duneSongGain > 0.10f,
           "dry desert sand avalanche activates both granular slide and Song of the Dunes");
    derivean::Frame wetDune = desert;
    wetDune.weather.rain = 1.5;
    const AcousticSnapshot wetSnap = interpretFrame(wetDune, pose, 0.85f, false, false);
    expect(wetSnap.sandSlideGain > 0.15f && wetSnap.duneSongGain == 0.0f,
           "rain moisture suppresses booming dune self-synchronization while keeping sand slide");
    derivean::Frame snowSlide = desert;
    snowSlide.weather.temperature = -8.0;
    snowSlide.weather.snowpack = 20.0;
    const AcousticSnapshot snowSlideSnap = interpretFrame(snowSlide, pose, 0.85f, false, false);
    expect(snowSlideSnap.duneSongGain == 0.0f, "cold snow avalanche never emits desert dune booming");

    // 4. End-to-end headless synthesis of Dig/Collapse impacts, footsteps on Granite, and booming dunes.
    AudioEngine engine;
    expect(engine.init(false), "headless Wave 2 AudioEngine init");
    desert.onGround = true;
    desert.groundMaterial = derivean::Material::Granite;
    desert.playerVelocity = {4.5, 0.0, 0.0};
    desert.impacts.push_back({{2.0, 1.0, 0.0}, derivean::Material::Granite, 0.8f, derivean::ImpactKind::Dig});
    desert.impacts.push_back({{-4.0, 2.0, 1.0}, derivean::Material::Basalt, 0.9f, derivean::ImpactKind::Collapse});
    engine.update(&desert, pose, 0.2f, false);
    desert.impacts.clear();
    for (int i = 0; i < 3; ++i) engine.update(&desert, pose, 0.2f, false); // crosses 1.75 m footstep stride

    std::vector<float> pcm(512 * 2, 0.0f);
    float peak = 0.0f;
    bool allFinite = true;
    for (int b = 0; b < 16; ++b) {
        engine.renderBlock(pcm.data(), 512);
        for (float v : pcm) {
            if (!std::isfinite(v)) allFinite = false;
            peak = std::max(peak, std::abs(v));
        }
    }
    expect(allFinite && peak > 0.02f && peak <= 1.0f, "Wave 2 foley + footsteps + booming dune render clean PCM");
    engine.destroy();
}

void testWave3ExtremeStormsFlightAndPolar() {
    using namespace derivean::audio;
    const ListenerPose pose{{0.0, 2.0, 0.0}, 0.0f, 0.0f};

    // 1. Bedard (2005) Tornado radius & rope-out pitch scaling + real StormRumble ISO 9613-1 distance filtering.
    derivean::Frame wedge{};
    wedge.eye = pose.eye;
    wedge.weather.temperature = 24.0;
    wedge.weather.humidity = 0.65;
    wedge.weather.pressure = 100200.0;
    wedge.storm.kind = 3;
    wedge.storm.tornadoStrength = 0.95;
    wedge.storm.tornadoPos = {240.0, 0.0, 0.0};
    wedge.storm.tornadoRadius = 150.0;
    wedge.storm.tornadoTouchdown = 1.0;
    wedge.storm.tornadoRopeOut = 0.0;
    const AcousticSnapshot wedgeSnap = interpretFrame(wedge, pose, 0.85f, false, false);

    derivean::Frame rope = wedge;
    rope.storm.tornadoRadius = 18.0;
    rope.storm.tornadoRopeOut = 0.9;
    const AcousticSnapshot ropeSnap = interpretFrame(rope, pose, 0.85f, false, false);
    expect(wedgeSnap.tornadoSampleGain > 0.35f && wedgeSnap.tornadoAzimuthRad > 1.0f,
           "nearby touchdown tornado drives binaural real StormRumble to the East");
    expect(ropeSnap.tornadoPitch > wedgeSnap.tornadoPitch + 0.35f,
           "Bedard (2005): thinning rope-out tornado rises in pitch vs wide wedge");

    // 2. Hurricane Eyewall fury vs eerie calm Eye of the Storm (360-deg distant low-passed rumble).
    derivean::Frame eyeFrame{};
    eyeFrame.eye = pose.eye;
    eyeFrame.weather.pressure = 94500.0;
    eyeFrame.weather.windX = 2.0;
    eyeFrame.storm.kind = 1;
    eyeFrame.storm.intensity = 0.95;
    eyeFrame.storm.radiusMax = 14000.0;
    eyeFrame.storm.distance = 1200.0;
    eyeFrame.storm.hurricaneWind = 0.05; // calm eye
    const AcousticSnapshot eyeSnap = interpretFrame(eyeFrame, pose, 0.85f, false, false);
    expect(eyeSnap.eyewallRumbleGain > 0.15f && eyeSnap.eyewallCutoffHz < 450.0f && eyeSnap.procWindGain < 0.06f,
           "Eye of the Hurricane hushes local wind while keeping deep distant 360-deg eyewall rumble");

    // 3. Aerodynamic flight / free-fall airspeed rush from playerVelocity (fades in stratosphere & silenced underwater).
    derivean::Frame flight{};
    flight.eye = {0.0, 120.0, 0.0};
    flight.ground = 0.0;
    flight.weather.pressure = 101325.0;
    flight.flying = true;
    flight.playerVelocity = {42.0, 0.0, 0.0};
    const AcousticSnapshot flightSnap = interpretFrame(flight, {flight.eye, 0.0f, 0.0f}, 0.85f, false, false);
    expect(flightSnap.windSampleGain > 0.15f && flightSnap.windPitch > 1.05f,
           "fast flight generates aerodynamic airspeed rush and rising wind pitch");
    derivean::Frame nearSpace = flight;
    nearSpace.weather.pressure = 400.0; // > 40 km stratosphere
    expect(interpretFrame(nearSpace, {nearSpace.eye, 0.0f, 0.0f}, 0.85f, false, false).windSampleGain < 0.01f,
           "upper stratosphere (< 1000 Pa) stays realistically thin instead of snapping back to sea-level wind");
    derivean::Frame diveFast = flight;
    diveFast.eye = {0.0, -2.0, 0.0};
    diveFast.waterLevel = 0.0;
    expect(interpretFrame(diveFast, {diveFast.eye, 0.0f, 0.0f}, 0.85f, false, false).windSampleGain < 0.01f,
           "underwater diving suppresses aerodynamic flight airspeed rush");

    // 4. Arctic blizzard & Laine (2016) Auroral Acoustics (calm cold dark night vs noisy/daytime).
    derivean::Frame polar{};
    polar.eye = pose.eye;
    polar.weather.temperature = -14.0;
    polar.weather.windX = 12.0;
    polar.weather.snow = 4.0;
    const AcousticSnapshot blizzSnap = interpretFrame(polar, pose, 0.85f, false, false);
    expect(blizzSnap.blizzardGain > 0.12f, "snowstorm + wind engages real CC0 Arctic blizzard bed");

    derivean::Frame auroraNight{};
    auroraNight.eye = pose.eye;
    auroraNight.sun = {0.0, -0.35, -0.93};
    auroraNight.weather.temperature = -12.0;
    auroraNight.weather.windX = 1.5;
    auroraNight.celestial.aurora.localIntensity = 0.95;
    const AcousticSnapshot auroraSnap = interpretFrame(auroraNight, pose, 0.85f, false, false);
    expect(auroraSnap.auroraCrackleGain > 0.01f,
           "Laine (2016): strong aurora on calm cold dark night triggers subtle TIL crackles");
    derivean::Frame auroraDay = auroraNight;
    auroraDay.sun = {0.0, 0.45, -0.89};
    expect(interpretFrame(auroraDay, pose, 0.85f, false, false).auroraCrackleGain == 0.0f,
           "daytime suppresses auroral TIL crackles");

    // 5. End-to-end headless synthesis of Tornado + Hurricane Eye + Blizzard + Aurora + Glacier Ice Cracks.
    AudioEngine engine;
    expect(engine.init(false), "headless Wave 3 AudioEngine init");
    derivean::Frame glacier = auroraNight;
    glacier.groundMaterial = derivean::Material::Ice;
    glacier.storm = wedge.storm;
    for (int i = 0; i < 6; ++i) engine.update(&glacier, pose, 0.2f, false);
    std::vector<float> pcm(512 * 2, 0.0f);
    float peak = 0.0f;
    bool allFinite = true;
    for (int b = 0; b < 16; ++b) {
        engine.renderBlock(pcm.data(), 512);
        for (float v : pcm) {
            if (!std::isfinite(v)) allFinite = false;
            peak = std::max(peak, std::abs(v));
        }
    }
    expect(allFinite && peak > 0.02f && peak <= 1.0f, "Wave 3 extreme storm/polar DSP renders finite bounded PCM");
    engine.destroy();
}

} // namespace

int main() {
    testOpusResourcesAndDecode();
    testIso9613MaekawaAndBinaural();
    testSceneAcousticsAndSynthesis();
    testWave2TravelingThunderFoleyAndDunes();
    testWave3ExtremeStormsFlightAndPolar();
    testVolcanicArrival();
    if (gFailures == 0) {
        std::printf("All DeRivean @audio physics tests PASSED (6 suites, 0 failures).\n");
        return 0;
    }
    std::fprintf(stderr, "%d @audio test assertions FAILED.\n", gFailures);
    return 1;
}
