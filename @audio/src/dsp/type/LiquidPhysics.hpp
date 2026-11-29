#pragma once

#include "dsp/type/NoiseOsc.hpp"
#include "dsp/type/SvfFilter.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::audio {

// Physical liquid micro-acoustics implementing:
// 1. Minnaert (1933) & van den Doel (2005) stochastic air-bubble resonators:
//    f_M(r) = (1 / (2*pi*r)) * sqrt(3*gamma*P0/rho) ~= 3.26 / r_mm kHz,
//    with viscous/thermal/radiation decay and upward pitch chirp as bubbles rise.
// 2. Nystuen (1986) underwater rainfall acoustic signature: characteristic broad 14-15 kHz
//    micro-bubble shimmer generated when raindrops strike the water surface overhead.
// Fixed 16-voice bank, zero heap allocations, subnormal-safe.
// See docs/credits/audio.md (Minnaert 1933; van den Doel 2005; Nystuen 1986).
struct LiquidPhysics {
    static constexpr size_t MaxBubbles = 16;

    struct Bubble {
        bool active{false};
        float phase{0.0f};
        float freqHz{1200.0f};
        float chirpPerSec{0.0f};
        float amp{0.0f};
        float decayPerSample{0.999f};
        float panL{0.7071f};
        float panR{0.7071f};

        void spawn(float radiusMm, float gain, float pan, float sampleRate, float chirpScale = 0.14f) noexcept {
            const float rMm = std::clamp(radiusMm, 0.35f, 8.0f);
            const float rM = rMm * 1e-3f;
            // Minnaert (1933) resonance at sea-level P0 = 101.3 kPa, gamma = 1.4: f_M ~= 3.26 / r_mm kHz.
            freqHz = std::clamp(3260.0f / rMm, 280.0f, 12000.0f);
            // van den Doel (2005) Eq. (2)-(3) in SI metres: d = 0.13 / r + 0.0072 / r^(3/2) (1/s),
            // and rising-bubble frequency chirp f(t) = f_M * (1 + xi * d * t) => df/dt = xi * d * f_M.
            const float dampRate = 0.13f / rM + 0.0072f / (rM * std::sqrt(rM));
            decayPerSample = std::exp(-dampRate / sampleRate);
            chirpPerSec = freqHz * std::clamp(chirpScale, 0.04f, 0.25f) * dampRate;
            amp = std::clamp(gain, 0.002f, 0.45f);
            phase = 0.0f;
            const float ang = (std::clamp(pan, -0.85f, 0.85f) + 1.0f) * 0.78539816f;
            panL = std::cos(ang);
            panR = std::sin(ang);
            active = true;
        }

        inline void renderSample(float invSrTwoPi, float invSr, float& outL, float& outR) noexcept {
            if (!active) return;
            const float s = std::sin(phase) * amp;
            outL += s * panL;
            outR += s * panR;
            phase += freqHz * invSrTwoPi;
            if (phase > 6.2831853f) phase -= 6.2831853f;
            freqHz = std::min(16000.0f, freqHz + chirpPerSec * invSr);
            amp *= decayPerSample;
            if (amp < 1e-4f) {
                amp = 0.0f;
                active = false;
            }
        }
    };

    std::array<Bubble, MaxBubbles> bubbles_{};
    NoiseOsc rng_{0x51A54B0Bu};
    SvfFilter nystuenPeakL_{};
    SvfFilter nystuenPeakR_{};
    SvfFilter nystuenMidL_{};
    SvfFilter nystuenMidR_{};
    float spawnAccum_{0.0f};
    float curUnderRain_{0.0f};

    void init(float sampleRate) noexcept {
        for (auto& b : bubbles_) b.active = false;
        nystuenPeakL_.reset(); nystuenPeakR_.reset();
        nystuenMidL_.reset();  nystuenMidR_.reset();
        // Nystuen (1986) Fig. 4: broad underwater rainfall peak at 14-15 kHz + secondary splash shoulder ~3.8 kHz.
        nystuenPeakL_.set(13800.0f, 1.35f, sampleRate);
        nystuenPeakR_.set(14500.0f, 1.35f, sampleRate);
        nystuenMidL_.set(3600.0f, 0.95f, sampleRate);
        nystuenMidR_.set(4100.0f, 0.95f, sampleRate);
        spawnAccum_ = 0.0f;
        curUnderRain_ = 0.0f;
    }

    // Spawns a physical burst of Minnaert bubbles for a discrete splash impact.
    void triggerSplashBurst(float energy01, float panNorm, bool big, float sampleRate) noexcept {
        const int count = big ? 6 : 3;
        for (int k = 0; k < count; ++k) {
            const float u = 0.5f * (rng_.white() + 1.0f);
            const float rMm = big ? (1.4f + 4.8f * u) : (0.7f + 2.2f * u);
            const float g = energy01 * (big ? 0.14f : 0.08f) * (0.5f + 0.5f * u);
            const float p = std::clamp(panNorm + rng_.white() * 0.25f, -0.85f, 0.85f);
            spawnSlot(rMm, g, p, sampleRate);
        }
    }

    // Renders stochastic Minnaert bubbles (stream, overhang drips, underwater foam) into above-water mix.
    void renderBubblesAdd(float* interleavedStereo, size_t frames, float sampleRate,
                          float streamRate01, float dripRate01, float surfBubble01) noexcept {
        const float rStream = std::max(0.0f, streamRate01) * 28.0f;
        const float rDrip = std::max(0.0f, dripRate01) * 5.5f;
        const float rSurf = std::max(0.0f, surfBubble01) * 12.0f;
        const float rateHz = rStream + rDrip + rSurf;
        if (rateHz > 0.1f) {
            spawnAccum_ += rateHz * (float(frames) / sampleRate);
            int spawned = 0;
            while (spawnAccum_ >= 1.0f && spawned < 4) {
                spawnAccum_ -= 1.0f;
                ++spawned;
                const float u = 0.5f * (rng_.white() + 1.0f);
                const float pick = 0.5f * (rng_.white() + 1.0f) * rateHz;
                const float pan = rng_.white() * 0.78f;
                if (pick < rDrip) {
                    // Overhang drop plink: crisp 0.75-2.0 mm bubble
                    spawnSlot(0.75f + 1.25f * u * u, 0.065f * dripRate01, pan, sampleRate, 0.18f);
                } else if (pick < rDrip + rSurf) {
                    // Deep breaking-wave / submerged bubble: 2.2-6.2 mm
                    spawnSlot(2.2f + 4.0f * u, 0.055f * surfBubble01, pan, sampleRate, 0.09f);
                } else {
                    // Mountain stream babble: power-law size distribution 0.95-4.6 mm (van den Doel 2005)
                    spawnSlot(0.95f + 3.65f * u * u, 0.048f * streamRate01, pan, sampleRate, 0.14f);
                }
            }
            if (spawnAccum_ > 4.0f) spawnAccum_ = 0.0f;
        }

        const float invSr = 1.0f / sampleRate;
        const float invSrTwoPi = 6.283185307179586f * invSr;
        for (size_t i = 0; i < frames; ++i) {
            float l = 0.0f, r = 0.0f;
            for (auto& b : bubbles_) {
                if (b.active) b.renderSample(invSrTwoPi, invSr, l, r);
            }
            interleavedStereo[i * 2 + 0] += l;
            interleavedStereo[i * 2 + 1] += r;
        }
    }

    // Renders Nystuen (1986) 14-15 kHz underwater rainfall shimmer AFTER the surface low-pass.
    void renderUnderwaterRainAdd(float* interleavedStereo, size_t frames, float targetGain, float smoothCoeff) noexcept {
        if (curUnderRain_ < 1e-4f && targetGain < 1e-4f) {
            curUnderRain_ = 0.0f;
            return;
        }
        for (size_t i = 0; i < frames; ++i) {
            curUnderRain_ += (targetGain - curUnderRain_) * smoothCoeff;
            if (curUnderRain_ < 1e-5f) continue;
            const float wL = rng_.white();
            const float wR = rng_.white();
            // Characteristic 14-15 kHz micro-bubble hiss + gentle 3.8 kHz larger-drop splash texture.
            const float sL = nystuenPeakL_.bandpass(wL) * 0.24f + nystuenMidL_.bandpass(wL) * 0.08f;
            const float sR = nystuenPeakR_.bandpass(wR) * 0.24f + nystuenMidR_.bandpass(wR) * 0.08f;
            interleavedStereo[i * 2 + 0] += sL * curUnderRain_;
            interleavedStereo[i * 2 + 1] += sR * curUnderRain_;
        }
    }

private:
    void spawnSlot(float radiusMm, float gain, float pan, float sampleRate, float chirpScale = 0.14f) noexcept {
        size_t slot = MaxBubbles;
        float quietest = 1e9f;
        for (size_t i = 0; i < MaxBubbles; ++i) {
            if (!bubbles_[i].active) { slot = i; break; }
            if (bubbles_[i].amp < quietest) { quietest = bubbles_[i].amp; slot = i; }
        }
        if (slot < MaxBubbles) {
            bubbles_[slot].spawn(radiusMm, gain, pan, sampleRate, chirpScale);
        }
    }
};

} // namespace derivean::audio
