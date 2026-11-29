#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::audio {

// Physically-scaled 4-line stereo Feedback Delay Network (FDN) modelling rocky canyon wall
// reflections and cave reverberation (Stautner & Puckette 1982; Jot & Chaigne 1991).
// Reflection round-trip delay scales dynamically with actual physical wall distance:
//   tau_0 = 2 * wallDistanceMeters / speedOfSoundMs
// clamped to [14 ms (2.4 m tight cave), 680 ms (~116 m wide valley)], with smooth fractional
// delay slewing and per-line stone + air absorption damping.
// Pre-allocated once during init() (512 KB heap, zero stack bloat, zero audio-thread allocations).
// See docs/credits/audio.md (Stautner & Puckette 1982; Jot & Chaigne 1991).
struct CanyonReverb {
    static constexpr size_t DelaySize = 32768; // 682 ms max at 48 kHz (power-of-two mask)
    static constexpr size_t DelayMask = DelaySize - 1;

    std::vector<float> buf_; // 4 contiguous lines of DelaySize floats (allocated once in init())
    size_t writeIdx_{0};
    std::array<float, 4> curDelay_{1200.0f, 1550.0f, 1960.0f, 2510.0f};
    std::array<float, 4> lp_{};
    float curWet_{0.0f};
    float curFb_{0.21f};
    float curDamp_{0.45f};

    void init() {
        if (buf_.size() != 4 * DelaySize) {
            buf_.assign(4 * DelaySize, 0.0f);
        }
        reset();
    }

    void reset() noexcept {
        if (!buf_.empty()) {
            std::fill(buf_.begin(), buf_.end(), 0.0f);
        }
        writeIdx_ = 0;
        lp_.fill(0.0f);
        curWet_ = 0.0f;
    }

    // Feeds `sendStereo` into the FDN and adds wet reflections into `outStereo` (dry signal untouched).
    // Keeping continuous open-air ambient out of `sendStereo` eliminates hallway comb-filtering on wind/rain.
    inline void processSendAdd(const float* sendStereo, float* outStereo, size_t frames,
                               float targetWet, float wallDistMeters, float speedOfSoundMs,
                               float feedback01, float damp01,
                               float sampleRate, float smoothCoeff) noexcept {
        if (buf_.size() != 4 * DelaySize || frames == 0) return;
        if (!std::isfinite(targetWet)) targetWet = 0.0f;
        if (!std::isfinite(wallDistMeters)) wallDistMeters = 220.0f;
        if (!std::isfinite(speedOfSoundMs) || speedOfSoundMs < 200.0f) speedOfSoundMs = 343.0f;
        if (!std::isfinite(feedback01)) feedback01 = 0.42f;
        if (!std::isfinite(damp01)) damp01 = 0.45f;
        if (!std::isfinite(sampleRate) || sampleRate <= 100.0f) sampleRate = 48000.0f;

        const float tgtWet = std::clamp(targetWet, 0.0f, 0.42f);
        if (curWet_ < 1e-4f && tgtWet < 1e-4f) {
            if (curWet_ > 0.0f) reset();
            return;
        }

        // Physical round-trip delay tau_0 = 2 * d_wall / c, spread across 4 incommensurate ratios.
        const float roundTripSec = (2.0f * std::clamp(wallDistMeters, 2.4f, 220.0f)) / std::clamp(speedOfSoundMs, 250.0f, 420.0f);
        const float baseSamples = std::clamp(roundTripSec * sampleRate, 0.014f * sampleRate, float(DelaySize - 8) * 0.48f);
        constexpr float kRatios[4] = {1.00f, 1.29f, 1.63f, 2.09f};
        std::array<float, 4> tgtDelay{};
        for (size_t k = 0; k < 4; ++k) {
            tgtDelay[k] = std::clamp(baseSamples * kRatios[k], 64.0f, float(DelaySize - 4));
        }
        // Snap delay immediately when waking from dry silence so initial echoes start at the true distance.
        if (curWet_ < 1e-4f) {
            curDelay_ = tgtDelay;
        }

        // Hadamard-normalized feedback gain strictly < 0.5 per row -> unconditionally stable.
        const float tgtFb = std::clamp(feedback01, 0.12f, 0.74f) * 0.5f;
        const float tgtDamp = std::clamp(damp01, 0.15f, 0.90f);
        if (curWet_ < 1e-4f) {
            curFb_ = tgtFb;
            curDamp_ = tgtDamp;
        }
        constexpr float kDelaySlew = 0.0004f; // smooth ~50 ms glide avoids Doppler warble while walking

        float* const line0 = buf_.data() + 0 * DelaySize;
        float* const line1 = buf_.data() + 1 * DelaySize;
        float* const line2 = buf_.data() + 2 * DelaySize;
        float* const line3 = buf_.data() + 3 * DelaySize;

        for (size_t i = 0; i < frames; ++i) {
            curWet_ += (tgtWet - curWet_) * smoothCoeff;
            curFb_ += (tgtFb - curFb_) * smoothCoeff;
            curDamp_ += (tgtDamp - curDamp_) * smoothCoeff;
            const float fb = curFb_;
            const float damp = curDamp_;
            const float keep = 1.0f - damp;
            for (size_t k = 0; k < 4; ++k) {
                curDelay_[k] += (tgtDelay[k] - curDelay_[k]) * kDelaySlew;
            }

            const float inL = std::isfinite(sendStereo[i * 2 + 0]) ? sendStereo[i * 2 + 0] : 0.0f;
            const float inR = std::isfinite(sendStereo[i * 2 + 1]) ? sendStereo[i * 2 + 1] : 0.0f;

            const float t0 = readFrac(line0, curDelay_[0]);
            const float t1 = readFrac(line1, curDelay_[1]);
            const float t2 = readFrac(line2, curDelay_[2]);
            const float t3 = readFrac(line3, curDelay_[3]);

            lp_[0] = lp_[0] * damp + t0 * keep;
            lp_[1] = lp_[1] * damp + t1 * keep;
            lp_[2] = lp_[2] * damp + t2 * keep;
            lp_[3] = lp_[3] * damp + t3 * keep;
            for (float& v : lp_) {
                if (!std::isfinite(v) || std::abs(v) < 1e-20f) v = 0.0f;
            }

            // Orthogonal 4x4 Hadamard mixing matrix (factor 0.5 folded into fb).
            const float a = lp_[0] + lp_[1];
            const float b = lp_[0] - lp_[1];
            const float c = lp_[2] + lp_[3];
            const float d = lp_[2] - lp_[3];

            const float inMono = (inL + inR) * 0.5f;
            line0[writeIdx_] = (a + c) * fb + inL * 0.65f;
            line1[writeIdx_] = (b + d) * fb + inR * 0.65f;
            line2[writeIdx_] = (a - c) * fb + inMono * 0.55f;
            line3[writeIdx_] = (b - d) * fb - (inL - inR) * 0.35f;
            writeIdx_ = (writeIdx_ + 1) & DelayMask;

            const float wetL = (lp_[0] + lp_[2]) * 0.55f;
            const float wetR = (lp_[1] + lp_[3]) * 0.55f;
            outStereo[i * 2 + 0] += wetL * curWet_;
            outStereo[i * 2 + 1] += wetR * curWet_;
        }
    }

private:
    [[nodiscard]] inline float readFrac(const float* line, float delaySamples) const noexcept {
        const size_t i0 = static_cast<size_t>(delaySamples);
        const float frac = delaySamples - float(i0);
        const float s0 = line[(writeIdx_ - i0) & DelayMask];
        const float s1 = line[(writeIdx_ - i0 - 1) & DelayMask];
        return s0 + (s1 - s0) * frac;
    }
};

} // namespace derivean::audio
