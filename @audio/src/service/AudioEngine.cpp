// Cohesive real-time SDL3 lock-free audio engine, triple-buffered snapshot exchange, and physical
// storm/thunder/splash/foley scheduler (740 lines). Kept in one owner so main-thread event scheduling
// and real-time audio-thread DSP callback invariants stay auditable side-by-side.
#include "service/AudioEngine.hpp"

#include "codec/fn/OpusDecode.hpp"
#include "physics/fn/Acoustics.hpp"
#include "scene/fn/FrameToAcoustics.hpp"

#include <SDL3/SDL_init.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

namespace derivean::audio {
namespace {

enum LoopSlot : size_t {
    LoopOceanWaves = 0,
    LoopOceanBeach,
    LoopOceanCliff,
    LoopRainLight,
    LoopRainSteady,
    LoopRainHeavy,
    LoopWaterDrops,
    LoopWindBase,
    LoopWindWhistle,
    LoopStream,
    LoopUnderwater,
    LoopBlizzard,
    LoopEyewall,
    LoopTornado,
};

uint32_t nextPrng(uint32_t& s) noexcept {
    s = s * 1664525u + 1013904223u;
    return s;
}

float nextRand01(uint32_t& s) noexcept {
    return float(nextPrng(s) >> 8) * (1.0f / 16777216.0f);
}

} // namespace

bool AudioEngine::init(bool openDevice) {
    if (initialized_) return true;

    const bool bankOk = loadEmbeddedSampleBank(bank_);
    const float sr = float(AudioSampleRate);

    loops_[LoopOceanWaves].configure(SoundId::OceanWaves, 0.11f, 0.055f, sr);
    loops_[LoopOceanBeach].configure(SoundId::OceanBeach, 0.37f, 0.068f, sr);
    loops_[LoopOceanCliff].configure(SoundId::OceanCliff, 0.63f, 0.049f, sr);
    loops_[LoopRainLight].configure(SoundId::RainLight, 0.21f, 0.073f, sr);
    loops_[LoopRainSteady].configure(SoundId::RainSteady, 0.47f, 0.081f, sr);
    loops_[LoopRainHeavy].configure(SoundId::RainHeavy, 0.79f, 0.077f, sr);
    loops_[LoopWaterDrops].configure(SoundId::WaterDrops, 0.53f, 0.092f, sr);
    loops_[LoopWindBase].configure(SoundId::WindBase, 0.17f, 0.061f, sr);
    loops_[LoopWindWhistle].configure(SoundId::WindWhistle, 0.89f, 0.084f, sr);
    loops_[LoopStream].configure(SoundId::Stream, 0.29f, 0.067f, sr);
    loops_[LoopUnderwater].configure(SoundId::Underwater, 0.41f, 0.053f, sr);
    loops_[LoopBlizzard].configure(SoundId::Blizzard, 0.33f, 0.059f, sr);
    loops_[LoopEyewall].configure(SoundId::StormRumble, 0.13f, 0.047f, sr);
    loops_[LoopTornado].configure(SoundId::StormRumble, 0.67f, 0.063f, sr);

    procAtmo_.init(sr);
    liquid_.init(sr);
    granular_.init(sr);
    oceanHead_.reset();
    tornadoHead_.reset();
    canyonReverb_.init();
    surfaceFilter1_.set(19500.0f, 0.707f, sr);
    surfaceFilter2_.set(19500.0f, 0.707f, sr);
    initialized_ = true;

    if (openDevice && SDL_WasInit(SDL_INIT_AUDIO)) {
        SDL_AudioSpec spec{};
        spec.format = SDL_AUDIO_F32;
        spec.channels = 2;
        spec.freq = int(AudioSampleRate);
        stream_ = SDL_OpenAudioDeviceStream(SDL_AUDIO_DEVICE_DEFAULT_PLAYBACK, &spec, &AudioEngine::sdlAudioCallback, this);
        if (stream_) {
            SDL_ResumeAudioStreamDevice(stream_);
            deviceOpen_ = true;
        } else {
            std::fprintf(stderr, "[audio] Playback device unavailable (continuing muted): %s\n", SDL_GetError());
        }
    }
    return bankOk;
}

void AudioEngine::resetWorld() {
    pendingThunders_.clear();
    lastImpulseTime_ = -1.0;
    footstepAccum_ = 0.0f;
    footstepRight_ = false;
    lastStepClip_ = SoundId::Count;
    lastImpactClip_ = SoundId::Count;
    glacierCrackCooldown_ = 8.0;
    tornadoDebrisCooldown_ = 0.8;
    lastUnderwater_ = false;
    resetGen_.fetch_add(1u, std::memory_order_release);
    AcousticSnapshot silent{};
    silent.muted = true;
    publishSnapshot(silent);
}

void AudioEngine::destroy() {
    if (stream_) {
        SDL_DestroyAudioStream(stream_);
        stream_ = nullptr;
    }
    deviceOpen_ = false;
    initialized_ = false;
    pendingThunders_.clear();
    ringHead_.store(0, std::memory_order_relaxed);
    ringTail_.store(0, std::memory_order_relaxed);
    publishedSlot_.store(0, std::memory_order_relaxed);
    writeSlot_ = 1;
    readSlot_ = 2;
    snapshots_.fill(AcousticSnapshot{});
    for (auto& l : loops_) l = DualPlayheadLoop{};
    for (auto& v : oneShots_) v = OneShotVoice{};
    surfaceFilter1_.reset();
    surfaceFilter2_.reset();
    oceanHead_.reset();
    tornadoHead_.reset();
    canyonReverb_.reset();
    liquid_.init(float(AudioSampleRate));
    granular_.init(float(AudioSampleRate));
    smoothSurfaceCutoff_ = 19500.0f;
    smoothMasterGain_ = 0.0f;
    lastImpulseTime_ = -1.0;
    footstepAccum_ = 0.0f;
    footstepRight_ = false;
    lastStepClip_ = SoundId::Count;
    lastImpactClip_ = SoundId::Count;
    glacierCrackCooldown_ = 8.0;
    tornadoDebrisCooldown_ = 0.8;
    lastUnderwater_ = false;
    activeOneShotCount_.store(0, std::memory_order_relaxed);
    lastPeak_.store(0.0f, std::memory_order_relaxed);
}

void AudioEngine::setMasterVolume(float volume01) noexcept {
    masterVolume_ = std::clamp(volume01, 0.0f, 1.5f);
}

void AudioEngine::setMuted(bool muted) noexcept {
    muted_ = muted;
}

void AudioEngine::triggerLightning(const derivean::LightningBolt& bolt) {
    enqueuePhysicalThunder(pendingThunders_, bolt, lastListener_.eye, lastTempC_, lastHumidity_, lastPressurePa_, rngState_);
}

void AudioEngine::triggerSplash(const Position& pos, float energy01, bool big) {
    const double dx = pos[0] - lastListener_.eye[0];
    const double dy = pos[1] - lastListener_.eye[1];
    const double dz = pos[2] - lastListener_.eye[2];
    const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
    const float atten = distanceGain(dist, 6.0, 260.0);
    if (atten < 0.005f) return;

    OneShotCommand cmd{};
    cmd.sound = big ? SoundId::SplashBig : SoundId::SplashSmall;
    cmd.gain = std::clamp(energy01, 0.15f, 1.0f) * atten * (big ? 0.85f : 0.55f);
    cmd.azimuthRad = spatialAzimuthRad(lastListener_.eye, lastListener_.yaw, pos);
    cmd.pitchRatio = 0.88f + 0.26f * nextRand01(rngState_);
    cmd.cutoffHz = airAbsorptionCutoffHz(dist, lastHumidity_, lastTempC_, lastPressurePa_);
    cmd.speedOfSoundMs = static_cast<float>(speedOfSound(lastTempC_, lastHumidity_));
    cmd.attackSec = 0.002f;
    cmd.splashBurst = true;
    cmd.bigSplash = big;
    pushOneShot(cmd);
}

void AudioEngine::triggerFoley(const Position& pos, Material material, FoleyAction action, float energy01,
                               float azimuthOverride) {
    if (!std::isfinite(energy01) || !std::isfinite(pos[0]) || !std::isfinite(pos[1]) || !std::isfinite(pos[2])) {
        return;
    }
    const MaterialFoleySpec spec = foleySpecForMaterial(material);
    if (spec.surface == FoleySurface::Liquid) return;

    const double dx = pos[0] - lastListener_.eye[0];
    const double dy = pos[1] - lastListener_.eye[1];
    const double dz = pos[2] - lastListener_.eye[2];
    const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
    const double refDist = (action == FoleyAction::Collapse) ? 7.0 : 3.5;
    const double maxDist = (action == FoleyAction::Collapse) ? 160.0 : 95.0;
    const float atten = distanceGain(dist, refDist, maxDist);
    if (atten < 0.01f) return;

    SoundId& lastRef = (action == FoleyAction::Step || action == FoleyAction::Land) ? lastStepClip_ : lastImpactClip_;
    const SoundId clip = selectFoleyClip(action, spec.surface, rngState_, lastRef);

    // Subtle organic micro-pitch variation + physical action weight (landings & collapses heavier/deeper).
    float actionPitch = 1.0f;
    float actionGain = 0.55f;
    switch (action) {
        case FoleyAction::Step:     actionPitch = 1.00f; actionGain = 0.34f; break;
        case FoleyAction::Land:     actionPitch = 0.88f; actionGain = 0.62f; break;
        case FoleyAction::Dig:      actionPitch = 1.00f; actionGain = 0.68f; break;
        case FoleyAction::Place:    actionPitch = 0.96f; actionGain = 0.60f; break;
        case FoleyAction::Collapse: actionPitch = 0.86f; actionGain = 0.88f; break;
    }
    const float jitter = 0.93f + 0.14f * nextRand01(rngState_);
    const float airCut = airAbsorptionCutoffHz(dist, lastHumidity_, lastTempC_, lastPressurePa_);

    OneShotCommand cmd{};
    cmd.sound = clip;
    cmd.gain = std::clamp(energy01, 0.08f, 1.0f) * atten * actionGain * spec.gainScale;
    cmd.azimuthRad = (std::abs(azimuthOverride) <= 3.2f)
        ? azimuthOverride
        : ((dist < 0.35) ? 0.0f : spatialAzimuthRad(lastListener_.eye, lastListener_.yaw, pos));
    cmd.pitchRatio = std::clamp(spec.pitchScale * actionPitch * jitter, 0.72f, 1.28f);
    cmd.cutoffHz = std::min(spec.brightnessHz, airCut);
    cmd.speedOfSoundMs = static_cast<float>(speedOfSound(lastTempC_, lastHumidity_));
    cmd.attackSec = 0.002f;
    pushOneShot(cmd);
}

void AudioEngine::update(const derivean::Frame* frame, const ListenerPose& listener, float dt, bool paused) {
    if (!std::isfinite(dt) || dt < 0.0f) dt = 0.0f;
    dt = std::min(dt, 0.25f);

    lastListener_ = listener;
    if (!frame) {
        AcousticSnapshot silent{};
        silent.muted = true;
        publishSnapshot(silent);
        return;
    }

    lastTempC_ = std::isfinite(frame->weather.temperature) ? frame->weather.temperature : 15.0;
    lastHumidity_ = std::clamp(std::isfinite(frame->weather.humidity) ? frame->weather.humidity : 0.5, 0.05, 1.0);
    lastPressurePa_ = (std::isfinite(frame->weather.pressure) && frame->weather.pressure > 0.0)
        ? frame->weather.pressure
        : 101325.0;

    // Discard stale local-ENU thunder positions on floating-origin recenter, globe teleport, or time jumps.
    if (frame->sphere.recentered || frame->timeJumped) {
        pendingThunders_.clear();
        footstepAccum_ = 0.0f;
    }
    if (frame->waves.time < lastImpulseTime_) {
        lastImpulseTime_ = -1.0;
    }

    const AcousticSnapshot snap = interpretFrame(*frame, listener, masterVolume_, muted_, paused);
    lastUnderwater_ = snap.underwater;
    publishSnapshot(snap);

    if (paused) {
        footstepAccum_ = 0.0f;
        return;
    }

    // 1. Emit splashes from new physical wave impulses (preserve multiple impulses on the same physics tick).
    double maxImpulseTime = lastImpulseTime_;
    for (const auto& imp : frame->waves.impulses) {
        if (imp.startTime > lastImpulseTime_) {
            maxImpulseTime = std::max(maxImpulseTime, imp.startTime);
            const Position pos{imp.origin.x, imp.origin.y, imp.origin.z};
            const float energy = float(std::clamp(imp.amplitude / 1.5, 0.2, 1.0));
            const bool isBig = imp.amplitude >= 0.45 || imp.kind != water::WaveImpulseKind::Splash;
            triggerSplash(pos, energy, isBig);
        }
    }
    lastImpulseTime_ = maxImpulseTime;

    // 2. Consume authoritative 3D lightning bolts from @engine (consumed by @audio; available to @render).
    for (const auto& bolt : frame->lightningBolts) {
        triggerLightning(bolt);
    }
    if (const auto& blast = frame->volcanicBlast; blast && !snap.underwater && blast->overpressurePa >= 0.08) {
        const Position& source = blast->source;
        const double distance = std::hypot(source[0] - listener.eye[0], source[1] - listener.eye[1], source[2] - listener.eye[2]);
        // These recordings have a sharp onset in their first 50 ms for the opening pressure front.
        constexpr SoundId recordings[] = {SoundId::Thunder04, SoundId::Thunder06};
        // The engine already advanced the pressure front to the listener. The reused low-frequency
        // pressure recordings provide the audible crack and rumble without adding a second delay.
        OneShotCommand boom{};
        boom.sound = recordings[blast->eventId % std::size(recordings)];
        boom.gain = float(std::clamp(0.18 * std::log1p(blast->overpressurePa), 0.0, 1.0))
                  * float(1.0 - 0.65 * frame->acoustics.overheadShelter);
        boom.azimuthRad = spatialAzimuthRad(listener.eye, listener.yaw, source);
        boom.pitchRatio = distance < 2000.0 ? 0.86f : 0.73f;
        boom.cutoffHz = airAbsorptionCutoffHz(distance, lastHumidity_, lastTempC_, lastPressurePa_);
        boom.speedOfSoundMs = float(blast->speedOfSoundMs);
        boom.attackSec = 0.002f;
        pushOneShot(boom);
    }

    // Prefer real level-0 voxel & 1/16 SurfaceCover material; only fall back to macro snowpack when ungrounded/unknown.
    const bool openAirSnow = (frame->weather.snowpack > 5.0) && (frame->acoustics.overheadShelter < 0.75)
        && (frame->groundMaterial == Material::Air);
    const bool wading = (frame->waterDepth.has_value() && *frame->waterDepth > 0.06f)
        || (frame->waterLevel.has_value() && (*frame->waterLevel > (listener.eye[1] - 1.56)));

    // 3. Consume discrete terrain/physics material impacts using physically-modulated real CC0 recordings.
    for (const auto& imp : frame->impacts) {
        if (imp.kind == ImpactKind::Land) {
            const MaterialFoleySpec spec = foleySpecForMaterial(imp.material);
            if (wading || spec.surface == FoleySurface::Liquid) {
                triggerSplash(imp.pos, imp.energy01, imp.energy01 > 0.55f);
                continue;
            }
            const Material landMat = openAirSnow ? Material::Snow : imp.material;
            triggerFoley(imp.pos, landMat, FoleyAction::Land, imp.energy01, 0.0f);
            continue;
        }
        FoleyAction act = FoleyAction::Dig;
        switch (imp.kind) {
            case ImpactKind::Dig:      act = FoleyAction::Dig; break;
            case ImpactKind::Place:    act = FoleyAction::Place; break;
            case ImpactKind::Land:     act = FoleyAction::Land; break;
            case ImpactKind::Collapse: act = FoleyAction::Collapse; break;
        }
        triggerFoley(imp.pos, imp.material, act, imp.energy01);
    }

    // 4. Physical footstep stride cadence using real CC0 stone/dirt/snow recordings & wading splashes.
    if (frame->onGround && !frame->flying && !snap.underwater) {
        const double hSpeed = std::hypot(frame->playerVelocity[0], frame->playerVelocity[2]);
        if (hSpeed > 0.65) {
            footstepAccum_ += float(hSpeed) * dt;
            constexpr float kStrideMeters = 1.75f;
            if (footstepAccum_ >= kStrideMeters) {
                footstepAccum_ = std::fmod(footstepAccum_, kStrideMeters);
                footstepRight_ = !footstepRight_;
                const float az = footstepRight_ ? 0.14f : -0.14f;
                const float speedNorm = std::clamp(float((hSpeed - 0.4) / 7.5), 0.35f, 0.92f);
                if (wading) {
                    OneShotCommand splash{};
                    splash.sound = SoundId::SplashSmall;
                    splash.gain = speedNorm * 0.28f;
                    splash.azimuthRad = az;
                    splash.pitchRatio = 0.94f + 0.18f * nextRand01(rngState_);
                    splash.cutoffHz = 16000.0f;
                    splash.speedOfSoundMs = snap.speedOfSoundMs;
                    splash.attackSec = 0.004f;
                    splash.splashBurst = true;
                    splash.bigSplash = false;
                    pushOneShot(splash);
                } else {
                    const Material stepMat = openAirSnow
                        ? Material::Snow
                        : (frame->groundMaterial != Material::Air ? frame->groundMaterial : Material::Soil);
                    // Thin 1/16 cover softly layers over substrate instead of sounding like full deep pack.
                    const float depthScale = frame->groundCoverSteps > 0
                        ? (0.55f + 0.45f * float(frame->groundCoverSteps) / 16.0f) : 1.0f;
                    triggerFoley(listener.eye, stepMat, FoleyAction::Step, speedNorm * depthScale, az);
                    // Audible squelch layer on physically wet/saturated 1/16 mud, wet sand, or slush.
                    if (frame->groundMoisture > 0.35f && frame->weather.temperature > -1.0) {
                        OneShotCommand squelch{};
                        squelch.sound = SoundId::SplashSmall;
                        squelch.gain = speedNorm * (frame->groundMoisture - 0.35f) * 0.24f;
                        squelch.azimuthRad = az;
                        squelch.pitchRatio = 0.78f + 0.16f * nextRand01(rngState_);
                        squelch.cutoffHz = 4200.0f;
                        squelch.speedOfSoundMs = snap.speedOfSoundMs;
                        squelch.attackSec = 0.006f;
                        squelch.splashBurst = true;
                        squelch.bigSplash = false;
                        pushOneShot(squelch);
                    }
                }
            }
        } else {
            footstepAccum_ = std::min(footstepAccum_, 1.2f);
        }
    } else {
        footstepAccum_ = 0.0f;
    }

    // 5. Periodic 3D glacier / frozen-lake thermal ice fractures when near glacial ice (gated by AGL).
    const double aglM = frame->ground.has_value() ? std::max(0.0, listener.eye[1] - *frame->ground) : 1e9;
    if (frame->groundMaterial == Material::Ice && frame->ground.has_value() && aglM < 120.0
        && frame->weather.temperature < 2.0 && !snap.underwater) {
        glacierCrackCooldown_ -= double(dt);
        if (glacierCrackCooldown_ <= 0.0) {
            glacierCrackCooldown_ = 14.0 + 20.0 * double(nextRand01(rngState_));
            const double az = double(nextRand01(rngState_)) * 6.283185307179586;
            const double horizDist = 18.0 + 92.0 * double(nextRand01(rngState_));
            const Position crackPos{listener.eye[0] + std::cos(az) * horizDist, *frame->ground, listener.eye[2] + std::sin(az) * horizDist};
            const double dist3d = std::hypot(horizDist, aglM);
            constexpr SoundId kIceCracks[3] = {SoundId::IceCrack01, SoundId::IceCrack02, SoundId::IceCrack03};
            OneShotCommand crack{};
            crack.sound = kIceCracks[nextPrng(rngState_) % 3];
            crack.gain = distanceGain(dist3d, 14.0, 160.0) * (0.42f + 0.30f * nextRand01(rngState_));
            crack.azimuthRad = spatialAzimuthRad(listener.eye, listener.yaw, crackPos);
            crack.pitchRatio = 0.86f + 0.24f * nextRand01(rngState_);
            crack.cutoffHz = airAbsorptionCutoffHz(dist3d, lastHumidity_, lastTempC_, lastPressurePa_);
            crack.speedOfSoundMs = snap.speedOfSoundMs;
            crack.attackSec = 0.003f;
            pushOneShot(crack);
        }
    }

    // 6. Sporadic 3D flying-debris rock/dirt impacts around a nearby touchdown tornado funnel.
    if (frame->storm.tornadoStrength > 0.35 && frame->storm.tornadoTouchdown > 0.45 && !snap.underwater) {
        const Position& tPos = frame->storm.tornadoPos;
        const double tDist = std::hypot(tPos[0] - listener.eye[0], tPos[2] - listener.eye[2]);
        if (tDist < 340.0) {
            tornadoDebrisCooldown_ -= double(dt);
            if (tornadoDebrisCooldown_ <= 0.0) {
                tornadoDebrisCooldown_ = (0.35 + 0.95 * double(nextRand01(rngState_))) / std::max(0.4, frame->storm.tornadoStrength);
                const double ang = double(nextRand01(rngState_)) * 6.283185307179586;
                const double rad = std::max(10.0, frame->storm.tornadoRadius * (0.7 + 1.4 * double(nextRand01(rngState_))));
                const Position debPos{tPos[0] + std::cos(ang) * rad, tPos[1] + 2.0 + 18.0 * double(nextRand01(rngState_)), tPos[2] + std::sin(ang) * rad};
                triggerFoley(debPos, (nextRand01(rngState_) < 0.65f) ? Material::Basalt : Material::Soil,
                             FoleyAction::Collapse, 0.45f + 0.45f * nextRand01(rngState_));
            }
        }
    }

    // 7. Advance delayed physical thunder arrival queue and push ready waves to the audio ring.
    size_t writeIdx = 0;
    for (size_t i = 0; i < pendingThunders_.size(); ++i) {
        auto& pt = pendingThunders_[i];
        pt.delayRemainingSec -= double(dt);
        if (pt.delayRemainingSec <= 0.0) {
            const float atten = distanceGain(pt.distanceMeters, 260.0, 14000.0);
            if (atten > 0.008f) {
                OneShotCommand cmd{};
                cmd.sound = pt.sound;
                cmd.gain = std::clamp(pt.intensity * atten * 1.15f, 0.0f, 1.1f);
                cmd.azimuthRad = spatialAzimuthRad(listener.eye, listener.yaw, pt.sourcePos);
                cmd.pitchRatio = pt.pitchRatio;
                cmd.cutoffHz = pt.cutoffHz;
                cmd.speedOfSoundMs = static_cast<float>(speedOfSound(lastTempC_, lastHumidity_));
                cmd.attackSec = pt.attackSec;
                pushOneShot(cmd);
            }
        } else {
            if (writeIdx != i) pendingThunders_[writeIdx] = pt;
            ++writeIdx;
        }
    }
    pendingThunders_.resize(writeIdx);
}

AudioStats AudioEngine::stats() const noexcept {
    AudioStats st{};
    st.deviceOpen = deviceOpen_;
    st.muted = muted_;
    st.underwater = lastUnderwater_;
    st.loadedClips = bank_.loadedCount;
    st.activeOneShots = activeOneShotCount_.load(std::memory_order_relaxed);
    st.pendingThunders = static_cast<uint32_t>(pendingThunders_.size());
    st.masterVolume = masterVolume_;
    st.peakLevel = lastPeak_.load(std::memory_order_relaxed);
    return st;
}

bool AudioEngine::pushOneShot(const OneShotCommand& cmd) noexcept {
    const uint32_t head = ringHead_.load(std::memory_order_relaxed);
    const uint32_t next = (head + 1u) % RingCapacity;
    if (next == ringTail_.load(std::memory_order_acquire)) return false;
    ring_[head] = cmd;
    ringHead_.store(next, std::memory_order_release);
    return true;
}

bool AudioEngine::popOneShot(OneShotCommand& out) noexcept {
    const uint32_t tail = ringTail_.load(std::memory_order_relaxed);
    if (tail == ringHead_.load(std::memory_order_acquire)) return false;
    out = ring_[tail];
    ringTail_.store((tail + 1u) % RingCapacity, std::memory_order_release);
    return true;
}

void AudioEngine::publishSnapshot(const AcousticSnapshot& snap) noexcept {
    snapshots_[writeSlot_] = snap;
    const uint8_t prev = publishedSlot_.exchange(static_cast<uint8_t>(writeSlot_ | 0x04u), std::memory_order_acq_rel);
    writeSlot_ = static_cast<uint8_t>(prev & 0x03u);
}

const AcousticSnapshot& AudioEngine::acquireSnapshot() noexcept {
    const uint8_t cur = publishedSlot_.load(std::memory_order_acquire);
    if (cur & 0x04u) {
        const uint8_t latest = publishedSlot_.exchange(readSlot_, std::memory_order_acq_rel);
        readSlot_ = static_cast<uint8_t>(latest & 0x03u);
    }
    return snapshots_[readSlot_];
}

void AudioEngine::renderBlock(float* interleavedStereo, size_t frames) noexcept {
    std::memset(interleavedStereo, 0, frames * 2 * sizeof(float));
    if (!initialized_ || frames == 0) return;

    const AcousticSnapshot& snap = acquireSnapshot();
    const float sr = float(AudioSampleRate);

    // Handle world reset cleanly on the audio thread (clears lingering loops, storms, reverb, filters & bubbles).
    const uint32_t gen = resetGen_.load(std::memory_order_acquire);
    if (gen != seenResetGen_) {
        seenResetGen_ = gen;
        for (auto& v : oneShots_) v.active = false;
        for (auto& l : loops_) {
            l.currentGain = 0.0f;
            l.targetGain = 0.0f;
            l.filter.reset();
        }
        procAtmo_.init(sr);
        canyonReverb_.reset();
        oceanHead_.reset();
        tornadoHead_.reset();
        liquid_.init(sr);
        granular_.init(sr);
        surfaceFilter1_.reset();
        surfaceFilter2_.reset();
        smoothSurfaceCutoff_ = 19500.0f;
        OneShotCommand dropped{};
        while (popOneShot(dropped)) {}
    }

    // Drain queued spatial one-shot events (thunder, splashes, footsteps, digs, collapses).
    OneShotCommand cmd{};
    while (popOneShot(cmd)) {
        size_t slot = MaxOneShots;
        float quietest = 1e9f;
        for (size_t i = 0; i < MaxOneShots; ++i) {
            if (!oneShots_[i].active) { slot = i; break; }
            if (oneShots_[i].gain < quietest) { quietest = oneShots_[i].gain; slot = i; }
        }
        if (slot < MaxOneShots) {
            oneShots_[slot].start(cmd.sound, cmd.gain, cmd.azimuthRad, cmd.pitchRatio,
                                  cmd.cutoffHz, sr, cmd.speedOfSoundMs, cmd.attackSec);
        }
        if (cmd.splashBurst) {
            liquid_.triggerSplashBurst(cmd.gain, std::sin(cmd.azimuthRad), cmd.bigSplash, sr);
        }
    }

    // 1. Update Kaimal (1972) wind turbulence & Selfridge (2018) Strouhal Aeolian canyon tones FIRST
    // so live gust pans/gains apply on the exact same block to both procedural and sampled wind.
    const float envSmooth = 1.0f - std::exp(-1.0f / (0.55f * sr));
    const float fastSmooth = 1.0f - std::exp(-1.0f / (0.14f * sr));
    procAtmo_.configureBlock(snap.procWindNorm, snap.procWindMs, snap.procAglMeters,
                             snap.procHurricane01, snap.procEnclosure01,
                             snap.procDustGain, snap.procTornadoGain, snap.tornadoAzimuthRad,
                             float(frames) / sr, sr, snap.speedOfSoundMs);

    // Update ambient loop targets.
    loops_[LoopOceanWaves].targetGain = snap.oceanWavesGain;
    loops_[LoopOceanWaves].cutoffHz = snap.oceanCutoffHz;
    loops_[LoopOceanBeach].targetGain = snap.oceanBeachGain;
    loops_[LoopOceanBeach].cutoffHz = snap.oceanCutoffHz;
    loops_[LoopOceanCliff].targetGain = snap.oceanCliffGain;
    loops_[LoopOceanCliff].cutoffHz = snap.oceanCutoffHz;
    loops_[LoopRainLight].targetGain = snap.rainLightGain;
    loops_[LoopRainLight].pitchRatio = snap.rainPitch;
    loops_[LoopRainLight].cutoffHz = snap.rainCutoffHz;
    loops_[LoopRainSteady].targetGain = snap.rainSteadyGain;
    loops_[LoopRainSteady].pitchRatio = snap.rainPitch;
    loops_[LoopRainSteady].cutoffHz = snap.rainCutoffHz;
    loops_[LoopRainHeavy].targetGain = snap.rainHeavyGain;
    loops_[LoopRainHeavy].pitchRatio = snap.rainPitch;
    loops_[LoopRainHeavy].cutoffHz = snap.rainCutoffHz;
    loops_[LoopWaterDrops].targetGain = snap.waterDropsGain;
    loops_[LoopWindBase].targetGain = snap.windSampleGain;
    loops_[LoopWindBase].pitchRatio = snap.windPitch;
    loops_[LoopWindBase].targetPanL = procAtmo_.liveGustPanL;
    loops_[LoopWindBase].targetPanR = procAtmo_.liveGustPanR;
    loops_[LoopWindWhistle].targetGain = snap.windWhistleGain;
    loops_[LoopWindWhistle].pitchRatio = snap.windPitch;
    loops_[LoopWindWhistle].targetPanL = procAtmo_.liveGustPanL;
    loops_[LoopWindWhistle].targetPanR = procAtmo_.liveGustPanR;
    loops_[LoopStream].targetGain = snap.streamGain;
    loops_[LoopUnderwater].targetGain = snap.underwaterGain;
    loops_[LoopBlizzard].targetGain = snap.blizzardGain;
    loops_[LoopBlizzard].pitchRatio = snap.blizzardPitch;
    loops_[LoopBlizzard].cutoffHz = snap.blizzardCutoffHz;
    loops_[LoopEyewall].targetGain = snap.eyewallRumbleGain;
    loops_[LoopEyewall].cutoffHz = snap.eyewallCutoffHz;
    loops_[LoopTornado].targetGain = snap.tornadoSampleGain;
    // Hold last tornado pitch, cutoff, and binaural heading during fade-out instead of snapping to center/18.5 kHz.
    if (snap.tornadoSampleGain > 1e-4f) {
        loops_[LoopTornado].pitchRatio = snap.tornadoPitch;
        loops_[LoopTornado].cutoffHz = snap.tornadoCutoffHz;
        tornadoHead_.configure(snap.tornadoAzimuthRad, sr, 0.92f, snap.speedOfSoundMs);
    }

    // Mix ocean surf layers through Brown & Duda (1998) wide-horizon binaural head-shadow + ITD,
    // and real CC0 StormRumble tornado core through its own 3D binaural head-shadow + ITD.
    oceanHead_.configure(snap.oceanAzimuthRad, sr, snap.oceanBinauralWidth, snap.speedOfSoundMs);
    constexpr size_t kSubChunk = 256;
    float oceanScratch[kSubChunk * 2];
    for (size_t off = 0; off < frames; off += kSubChunk) {
        const size_t n = std::min(kSubChunk, frames - off);
        std::memset(oceanScratch, 0, n * 2 * sizeof(float));
        loops_[LoopOceanWaves].renderAdd(bank_, oceanScratch, n, sr, envSmooth, snap.waveSurgeMod);
        loops_[LoopOceanBeach].renderAdd(bank_, oceanScratch, n, sr, envSmooth, snap.waveSurgeMod);
        loops_[LoopOceanCliff].renderAdd(bank_, oceanScratch, n, sr, envSmooth, snap.waveSurgeMod);
        for (size_t i = 0; i < n; ++i) {
            float ol = oceanScratch[i * 2 + 0];
            float or_ = oceanScratch[i * 2 + 1];
            oceanHead_.processStereoInPlace(ol, or_);
            interleavedStereo[(off + i) * 2 + 0] += ol;
            interleavedStereo[(off + i) * 2 + 1] += or_;
        }
        if (snap.tornadoSampleGain > 1e-4f || loops_[LoopTornado].currentGain > 1e-4f) {
            std::memset(oceanScratch, 0, n * 2 * sizeof(float));
            loops_[LoopTornado].renderAdd(bank_, oceanScratch, n, sr, envSmooth, 1.0f);
            for (size_t i = 0; i < n; ++i) {
                const float mono = 0.5f * (oceanScratch[i * 2 + 0] + oceanScratch[i * 2 + 1]);
                tornadoHead_.processMonoAdd(mono, 1.0f, interleavedStereo[(off + i) * 2 + 0], interleavedStereo[(off + i) * 2 + 1]);
            }
        } else if (loops_[LoopTornado].currentGain > 0.0f) {
            loops_[LoopTornado].currentGain = 0.0f;
            tornadoHead_.reset();
        }
    }

    loops_[LoopRainLight].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, snap.rainSquallMod);
    loops_[LoopRainSteady].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, snap.rainSquallMod);
    loops_[LoopRainHeavy].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, snap.rainSquallMod);
    loops_[LoopWaterDrops].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, 1.0f);
    loops_[LoopWindBase].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, procAtmo_.liveGustGain);
    loops_[LoopWindWhistle].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, procAtmo_.liveGustGain);
    loops_[LoopBlizzard].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, procAtmo_.liveGustGain);
    loops_[LoopEyewall].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, 1.0f);
    loops_[LoopStream].renderAdd(bank_, interleavedStereo, frames, sr, envSmooth, 1.0f);

    // Minnaert (1933) / van den Doel (2005) stochastic bubbles for streams, overhang drips & foam.
    liquid_.renderBubblesAdd(interleavedStereo, frames, sr, snap.streamBubbleRate, snap.dripBubbleRate, snap.surfBubbleRate);

    for (size_t i = 0; i < frames; ++i) {
        procAtmo_.processSample(snap.procWindGain, snap.procDustGain, snap.procTornadoGain,
                                snap.auroraCrackleGain, envSmooth,
                                interleavedStereo[i * 2 + 0], interleavedStereo[i * 2 + 1]);
    }

    // Douady (2006) granular sand avalanche & Song of the Dunes.
    granular_.renderAdd(interleavedStereo, frames, sr, snap.sandSlideGain, snap.duneSongGain, envSmooth);

    // 2. Render spatial impulses (footsteps, digging, collapses, splashes, thunder) and feed ONLY impulses
    // (plus subtle ambient inside true roofed caves) into the physically-delayed CanyonReverb FDN.
    // Open-air ambient wind/rain/ocean stays completely free of FDN comb-filtering.
    float oneShotScratch[kSubChunk * 2];
    float reverbSend[kSubChunk * 2];
    const float tgtAmbSend = std::clamp(snap.reverbAmbientSend, 0.0f, 0.35f);
    for (size_t off = 0; off < frames; off += kSubChunk) {
        const size_t n = std::min(kSubChunk, frames - off);
        std::memset(oneShotScratch, 0, n * 2 * sizeof(float));
        for (auto& v : oneShots_) {
            if (v.active) {
                v.renderAdd(bank_, oneShotScratch, n);
            }
        }
        for (size_t i = 0; i < n; ++i) {
            smoothReverbAmbSend_ += (tgtAmbSend - smoothReverbAmbSend_) * envSmooth;
            const size_t dst = (off + i) * 2;
            const float osL = oneShotScratch[i * 2 + 0];
            const float osR = oneShotScratch[i * 2 + 1];
            reverbSend[i * 2 + 0] = osL + interleavedStereo[dst + 0] * smoothReverbAmbSend_;
            reverbSend[i * 2 + 1] = osR + interleavedStereo[dst + 1] * smoothReverbAmbSend_;
            interleavedStereo[dst + 0] += osL;
            interleavedStereo[dst + 1] += osR;
        }
        canyonReverb_.processSendAdd(reverbSend, interleavedStereo + off * 2, n,
                                     snap.reverbWet, snap.reverbWallDistM, snap.speedOfSoundMs,
                                     snap.reverbFeedback, snap.reverbDamp, sr, envSmooth);
    }
    uint32_t liveVoices = 0;
    for (const auto& v : oneShots_) {
        if (v.active) ++liveVoices;
    }
    activeOneShotCount_.store(liveVoices, std::memory_order_relaxed);

    // 3. Apply cascaded 24 dB/oct surface low-pass when diving underwater, smoothed in log-frequency
    // and smoothly crossfaded to dry across [16.5..18.5] kHz before bypass so emergence never clicks.
    const float cutoffAlpha = 1.0f - std::exp(-(float(frames) / sr) / 0.085f);
    const float targetCutoff = std::clamp(snap.surfaceLowpassHz, 200.0f, 19500.0f);
    const float logCur = std::log(std::max(smoothSurfaceCutoff_, 200.0f));
    const float logTgt = std::log(targetCutoff);
    smoothSurfaceCutoff_ = std::exp(logCur + (logTgt - logCur) * cutoffAlpha);
    if (smoothSurfaceCutoff_ < 18500.0f) {
        const float wet = std::clamp((18500.0f - smoothSurfaceCutoff_) / 2000.0f, 0.0f, 1.0f);
        surfaceFilter1_.set(smoothSurfaceCutoff_, 0.707f, sr);
        surfaceFilter2_.set(smoothSurfaceCutoff_, 0.707f, sr);
        for (size_t i = 0; i < frames; ++i) {
            const float dryL = interleavedStereo[i * 2 + 0];
            const float dryR = interleavedStereo[i * 2 + 1];
            float fL = dryL;
            float fR = dryR;
            surfaceFilter1_.processLowpass(fL, fR);
            surfaceFilter2_.processLowpass(fL, fR);
            interleavedStereo[i * 2 + 0] = dryL + (fL - dryL) * wet;
            interleavedStereo[i * 2 + 1] = dryR + (fR - dryR) * wet;
        }
    } else {
        surfaceFilter1_.reset();
        surfaceFilter2_.reset();
    }

    // 4. Add unfiltered hydrophone underwater bed + Nystuen (1986) 14-15 kHz underwater rainfall shimmer.
    loops_[LoopUnderwater].renderAdd(bank_, interleavedStereo, frames, sr, fastSmooth, 1.0f);
    liquid_.renderUnderwaterRainAdd(interleavedStereo, frames, snap.underwaterRainGain, fastSmooth);

    // 5. Smooth master gain + NaN-safe soft tanh limiter to prevent harsh digital clipping.
    const float targetMaster = snap.muted ? 0.0f : (std::isfinite(snap.masterGain) ? snap.masterGain : 0.0f);
    float peak = 0.0f;
    for (size_t i = 0; i < frames; ++i) {
        smoothMasterGain_ += (targetMaster - smoothMasterGain_) * fastSmooth;
        const float rawL = std::isfinite(interleavedStereo[i * 2 + 0]) ? interleavedStereo[i * 2 + 0] : 0.0f;
        const float rawR = std::isfinite(interleavedStereo[i * 2 + 1]) ? interleavedStereo[i * 2 + 1] : 0.0f;
        const float l = std::tanh(rawL * smoothMasterGain_);
        const float r = std::tanh(rawR * smoothMasterGain_);
        interleavedStereo[i * 2 + 0] = l;
        interleavedStereo[i * 2 + 1] = r;
        peak = std::max(peak, std::max(std::abs(l), std::abs(r)));
    }
    lastPeak_.store(peak, std::memory_order_relaxed);
}

void SDLCALL AudioEngine::sdlAudioCallback(void* userdata, SDL_AudioStream* stream,
                                           int additionalAmount, int /*totalAmount*/) {
    if (!userdata || !stream || additionalAmount <= 0) return;
    auto* self = static_cast<AudioEngine*>(userdata);
    constexpr size_t kChunkFrames = 256;
    float buf[kChunkFrames * 2];

    int bytesRemaining = additionalAmount;
    while (bytesRemaining > 0) {
        const size_t frames = std::min(kChunkFrames, static_cast<size_t>(bytesRemaining / (2 * int(sizeof(float)))));
        if (frames == 0) break;
        self->renderBlock(buf, frames);
        SDL_PutAudioStreamData(stream, buf, int(frames * 2 * sizeof(float)));
        bytesRemaining -= int(frames * 2 * sizeof(float));
    }
}

} // namespace derivean::audio
