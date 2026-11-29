#pragma once

#include "dsp/type/NoiseOsc.hpp"
#include "dsp/type/SvfFilter.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::audio {

// Granular sand-avalanche cascade + The Song of the Dunes (Douady et al. 2006):
// When dry desert sand avalanches down a slipface, colliding grains self-synchronize into a
// coherent acoustic shear drone around f_dune ~= 0.4 * sqrt(g / d_grain) (~78-102 Hz) plus
// soft 2nd/3rd harmonics alongside the broadband hiss of cascading quartz grains.
// Zero heap allocations, subnormal-safe, NaN-safe.
// See docs/credits/audio.md (Douady et al. 2006).
struct GranularAcoustics {
    NoiseOsc rngL_{0xD04E5001u};
    NoiseOsc rngR_{0xD04E5002u};
    SvfFilter sandBpL_{};
    SvfFilter sandBpR_{};
    SvfFilter droneLp_{};

    float phase1_{0.0f};
    float phase2_{0.0f};
    float phase3_{0.0f};
    float driftPhase_{0.0f};
    float curSlideGain_{0.0f};
    float curSongGain_{0.0f};

    void init(float sampleRate) noexcept {
        sandBpL_.reset(); sandBpR_.reset();
        droneLp_.reset();
        sandBpL_.set(2400.0f, 0.85f, sampleRate);
        sandBpR_.set(2750.0f, 0.85f, sampleRate);
        droneLp_.set(340.0f, 0.707f, sampleRate);
        phase1_ = phase2_ = phase3_ = driftPhase_ = 0.0f;
        curSlideGain_ = curSongGain_ = 0.0f;
    }

    void renderAdd(float* interleavedStereo, size_t frames, float sampleRate,
                   float targetSlideGain, float targetSongGain, float smoothCoeff) noexcept {
        if (!std::isfinite(sampleRate) || sampleRate <= 100.0f) return;
        if (!std::isfinite(smoothCoeff)) smoothCoeff = 0.001f;
        smoothCoeff = std::clamp(smoothCoeff, 0.0f, 1.0f);
        if (!std::isfinite(targetSlideGain)) targetSlideGain = 0.0f;
        if (!std::isfinite(targetSongGain)) targetSongGain = 0.0f;
        targetSlideGain = std::clamp(targetSlideGain, 0.0f, 0.65f);
        targetSongGain = std::clamp(targetSongGain, 0.0f, 0.45f);

        if (curSlideGain_ < 1e-6f && targetSlideGain < 1e-6f) curSlideGain_ = 0.0f;
        if (curSongGain_ < 1e-6f && targetSongGain < 1e-6f) curSongGain_ = 0.0f;
        if (curSlideGain_ == 0.0f && targetSlideGain == 0.0f
            && curSongGain_ == 0.0f && targetSongGain == 0.0f) {
            return;
        }

        // Douady et al. (2006): f_dune ~= 0.4 * sqrt(9.81 / 2.1e-4 m) ~= 86.5 Hz with gentle slip-rate drift.
        driftPhase_ += (float(frames) / sampleRate) * 0.55f;
        if (driftPhase_ > 628.318f) driftPhase_ -= 628.318f;
        const float fDune = 86.5f + 3.8f * std::sin(driftPhase_) + 1.6f * std::sin(driftPhase_ * 2.17f);
        const float twoPiOverSr = 6.283185307179586f / sampleRate;
        const float w1 = fDune * twoPiOverSr;
        const float w2 = fDune * 2.004f * twoPiOverSr;
        const float w3 = fDune * 2.995f * twoPiOverSr;

        for (size_t i = 0; i < frames; ++i) {
            curSlideGain_ += (targetSlideGain - curSlideGain_) * smoothCoeff;
            curSongGain_ += (targetSongGain - curSongGain_) * smoothCoeff;

            float l = 0.0f, r = 0.0f;
            if (curSlideGain_ > 1e-4f) {
                // Fine cascading quartz grains sliding down slope.
                l += sandBpL_.bandpass(rngL_.pink()) * curSlideGain_ * 0.55f;
                r += sandBpR_.bandpass(rngR_.pink()) * curSlideGain_ * 0.55f;
            }
            if (curSongGain_ > 1e-4f) {
                // Self-synchronized booming dune shear harmonic wave + slight granular roughness modulation.
                const float rawDrone = 0.72f * std::sin(phase1_) + 0.22f * std::sin(phase2_) + 0.06f * std::sin(phase3_);
                const float roughMod = 0.88f + 0.12f * rngL_.brownNoise();
                const float song = droneLp_.lowpass(rawDrone * roughMod) * curSongGain_;
                l += song;
                r += song;
                phase1_ += w1; if (phase1_ > 6.2831853f) phase1_ -= 6.2831853f;
                phase2_ += w2; if (phase2_ > 6.2831853f) phase2_ -= 6.2831853f;
                phase3_ += w3; if (phase3_ > 6.2831853f) phase3_ -= 6.2831853f;
            }
            interleavedStereo[i * 2 + 0] += l;
            interleavedStereo[i * 2 + 1] += r;
        }
    }
};

} // namespace derivean::audio
