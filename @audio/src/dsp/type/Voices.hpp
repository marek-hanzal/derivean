#pragma once

#include "codec/type/AudioClip.hpp"
#include "dsp/type/BinauralPanner.hpp"
#include "dsp/type/SvfFilter.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::audio {

// Non-repeating ambient bed voice: blends two staggered playheads (50% phase offset with slow LFO
// crossfade and subtle pitch drift) so natural ambience never exhibits an audible loop boundary.
struct DualPlayheadLoop {
    SoundId sound{SoundId::WindBase};
    double posA{0.0};
    double posB{0.0};
    float lfoPhase{0.0f};
    float lfoRateHz{0.07f};
    float currentGain{0.0f};
    float targetGain{0.0f};
    float curPitch{1.0f};
    float pitchRatio{1.0f};
    float curCutoffHz{18500.0f};
    float cutoffHz{18500.0f};
    float curPanL{1.0f};
    float curPanR{1.0f};
    float targetPanL{1.0f};
    float targetPanR{1.0f};
    StereoSvf filter{};
    bool seeded{false};

    void configure(SoundId id, float phaseSeed, float lfoHz, float sampleRate) noexcept {
        sound = id;
        lfoPhase = phaseSeed;
        lfoRateHz = lfoHz;
        curCutoffHz = cutoffHz = 18500.0f;
        curPitch = pitchRatio = 1.0f;
        filter.set(18500.0f, 0.707f, sampleRate);
    }

    inline void renderAdd(const SampleBank& bank, float* interleavedStereo, size_t frames,
                          float sampleRate, float smoothCoeff, float dynMod = 1.0f) noexcept {
        const AudioClip& clip = bank.get(sound);
        if (clip.empty()) return;
        const float effTarget = targetGain * dynMod;
        if (currentGain < 1e-4f && effTarget < 1e-4f) {
            currentGain = 0.0f;
            return;
        }
        const double n = double(clip.frameCount());
        if (!seeded) {
            posA = std::fmod(double(lfoPhase) * 1973.0, n);
            posB = std::fmod(posA + n * 0.5, n);
            seeded = true;
        }
        // Smooth filter cutoff in log-frequency and pitch smoothly per block (zero abrupt steps).
        const float blockAlpha = 1.0f - std::exp(-(float(frames) / sampleRate) / 0.45f);
        const float tgtFc = std::clamp(cutoffHz, 120.0f, 19500.0f);
        curCutoffHz = std::exp(std::log(std::max(curCutoffHz, 120.0f)) * (1.0f - blockAlpha) + std::log(tgtFc) * blockAlpha);
        curPitch += (std::clamp(pitchRatio, 0.5f, 2.0f) - curPitch) * blockAlpha;
        filter.set(curCutoffHz, 0.707f, sampleRate);

        // Block-rate LFO blend weights (LFO <= 0.1 Hz changes < 0.003 per 256-sample block)
        // and locked 50% playhead offset so heads never drift together and comb-filter.
        lfoPhase += (2.0f * 3.14159265358979323846f * lfoRateHz * float(frames)) / sampleRate;
        if (lfoPhase > 6.2831853f) lfoPhase -= 6.2831853f;
        const float mixAngle = (0.5f + 0.32f * std::sin(lfoPhase)) * 1.5707963f;
        const float wA = std::cos(mixAngle);
        const float wB = std::sin(mixAngle);
        const double step = double(curPitch);
        const bool isStereo = clip.channels >= 2;

        for (size_t i = 0; i < frames; ++i) {
            currentGain += (effTarget - currentGain) * smoothCoeff;
            curPanL += (targetPanL - curPanL) * smoothCoeff;
            curPanR += (targetPanR - curPanR) * smoothCoeff;
            if (currentGain < 1e-5f) continue;

            float l{}, r{};
            if (isStereo) {
                l = clip.sampleLinear(posA, 0, true) * wA + clip.sampleLinear(posB, 0, true) * wB;
                r = clip.sampleLinear(posA, 1, true) * wA + clip.sampleLinear(posB, 1, true) * wB;
            } else {
                const float sA = clip.sampleLinear(posA, 0, true);
                const float sB = clip.sampleLinear(posB, 0, true);
                l = sA * wA + sB * wB;
                r = sA * wB + sB * wA;
            }

            filter.processLowpass(l, r);
            interleavedStereo[i * 2 + 0] += l * currentGain * curPanL;
            interleavedStereo[i * 2 + 1] += r * currentGain * curPanR;

            posA += step;
            if (posA >= n) posA -= n;
            posB += step;
            if (posB >= n) posB -= n;
        }
    }
};

// Spatialized 3D one-shot voice with Brown & Duda (1998) binaural head-shadow + Woodworth ITD
// for thunderclaps, distant secondary channel rumbles, and splashes.
struct OneShotVoice {
    bool active{false};
    SoundId sound{SoundId::Thunder01};
    double pos{0.0};
    double pitchRatio{1.0};
    float gain{1.0f};
    float fadeInSamples{120.0f};
    SvfFilter lpFilter{};
    BinauralHead head{};

    void start(SoundId id, float g, float azimuthRad, float pitch, float cutoffHz,
               float sampleRate, float cMs = 343.0f, float attackSec = 0.004f) noexcept {
        active = true;
        sound = id;
        pos = 0.0;
        pitchRatio = std::clamp(double(pitch), 0.55, 1.55);
        gain = g;
        fadeInSamples = std::max(8.0f, attackSec * sampleRate);
        lpFilter.reset();
        lpFilter.set(cutoffHz, 0.707f, sampleRate);
        head.reset();
        head.configure(azimuthRad, sampleRate, 1.0f, cMs, true);
    }

    inline void renderAdd(const SampleBank& bank, float* interleavedStereo, size_t frames) noexcept {
        if (!active) return;
        const AudioClip& clip = bank.get(sound);
        const double n = double(clip.frameCount());
        if (n <= 1.0) {
            active = false;
            return;
        }
        for (size_t i = 0; i < frames; ++i) {
            if (pos >= n - 1.0) {
                active = false;
                break;
            }
            const float env = (pos < double(fadeInSamples)) ? static_cast<float>(pos / double(fadeInSamples)) : 1.0f;
            const float raw = clip.sampleLinear(pos, 0, false);
            const float filtered = lpFilter.lowpass(raw) * env;
            head.processMonoAdd(filtered, gain, interleavedStereo[i * 2 + 0], interleavedStereo[i * 2 + 1]);
            pos += pitchRatio;
        }
    }
};

} // namespace derivean::audio
