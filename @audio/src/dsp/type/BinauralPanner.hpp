#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::audio {

// Analytical binaural spatializer implementing:
// 1. Woodworth (1938) spherical-head Interaural Time Delay (ITD): dt = (a / c) * (theta + sin(theta)).
// 2. Brown & Duda (1998) structural 1-pole/1-zero spherical head-shadowing IIR filter per ear.
// Fixed 64-sample delay lines (zero heap alloc), unconditionally stable, subnormal-safe.
// See docs/credits/audio.md (Brown & Duda 1998).
struct BinauralHead {
    static constexpr size_t DelaySize = 64;
    static constexpr size_t DelayMask = DelaySize - 1;
    static constexpr float HeadRadiusM = 0.0875f; // standard adult acoustic head radius (m)

    // Per-ear Brown & Duda (1998) first-order head-shadowing filter state
    struct EarFilter {
        float b0{1.0f}, b1{0.0f}, a1{0.0f};
        float x1{0.0f}, y1{0.0f};

        void set(float earAngleRad, float sampleRate, float cMs = 343.0f) noexcept {
            // Brown & Duda (1998) Eq. (3)-(4): theta_min = 150 deg, alpha_min = 0.1, beta = 2c/a.
            constexpr float kPi = 3.14159265358979323846f;
            constexpr float kAlphaMin = 0.10f;
            constexpr float kThetaMin = 150.0f * kPi / 180.0f;
            if (!std::isfinite(earAngleRad)) earAngleRad = kPi * 0.5f;
            if (!std::isfinite(sampleRate) || sampleRate <= 100.0f) sampleRate = 48000.0f;
            if (!std::isfinite(cMs)) cMs = 343.0f;
            const float th = std::clamp(earAngleRad, 0.0f, kPi);
            const float alpha = (1.0f + kAlphaMin * 0.5f)
                + (1.0f - kAlphaMin * 0.5f) * std::cos(std::min(th / kThetaMin, 1.0f) * kPi);
            const float beta = (2.0f * std::clamp(cMs, 250.0f, 420.0f) / HeadRadiusM) / (2.0f * sampleRate);
            const float invDen = 1.0f / (1.0f + beta);
            b0 = (alpha + beta) * invDen;
            b1 = (beta - alpha) * invDen;
            a1 = (beta - 1.0f) * invDen;
        }

        void reset() noexcept { x1 = y1 = 0.0f; }

        [[nodiscard]] inline float process(float x) noexcept {
            if (!std::isfinite(x)) x = 0.0f;
            const float y = b0 * x + b1 * x1 - a1 * y1;
            x1 = x;
            y1 = (!std::isfinite(y) || std::abs(y) < 1e-20f) ? 0.0f : y;
            return y1;
        }
    };

    std::array<float, DelaySize> bufL{};
    std::array<float, DelaySize> bufR{};
    size_t writeIdx{0};
    EarFilter hsL{};
    EarFilter hsR{};
    float curDelayL{0.0f};
    float curDelayR{0.0f};
    float tgtDelayL{0.0f};
    float tgtDelayR{0.0f};

    void reset() noexcept {
        bufL.fill(0.0f);
        bufR.fill(0.0f);
        writeIdx = 0;
        hsL.reset();
        hsR.reset();
        curDelayL = curDelayR = tgtDelayL = tgtDelayR = 0.0f;
    }

    // Configures ITD & head-shadow filters for signed horizontal azimuth theta in [-pi/2, +pi/2]
    // (+ = source to listener's right ear, - = source to listener's left ear).
    // `widthScale` in [0..1] softens binaural cues for wide diffuse sources (e.g. ocean horizon).
    // Set `immediate = true` for newly started one-shots so initial transients carry exact Woodworth ITD.
    void configure(float azimuthRad, float sampleRate, float widthScale = 1.0f,
                   float cMs = 343.0f, bool immediate = false) noexcept {
        constexpr float kHalfPi = 1.5707963267948966f;
        if (!std::isfinite(azimuthRad)) azimuthRad = 0.0f;
        if (!std::isfinite(widthScale)) widthScale = 0.0f;
        if (!std::isfinite(sampleRate) || sampleRate <= 100.0f) sampleRate = 48000.0f;
        if (!std::isfinite(cMs)) cMs = 343.0f;
        const float th = std::clamp(azimuthRad, -kHalfPi, kHalfPi) * std::clamp(widthScale, 0.0f, 1.0f);
        const float absTh = std::abs(th);

        // Woodworth ITD (samples): contralateral ear delayed by (a/c) * (|theta| + sin(|theta|)).
        const float itdSamples = std::min(40.0f, (HeadRadiusM / std::max(cMs, 250.0f)) * (absTh + std::sin(absTh)) * sampleRate);
        tgtDelayL = (th > 0.0f) ? itdSamples : 0.0f;
        tgtDelayR = (th < 0.0f) ? itdSamples : 0.0f;
        if (immediate) {
            curDelayL = tgtDelayL;
            curDelayR = tgtDelayR;
        }

        // Angle of incidence from each ear's normal: right ear faces +pi/2, left ear faces -pi/2.
        const float earAngleR = std::abs(kHalfPi - th);
        const float earAngleL = std::abs(kHalfPi + th);
        hsL.set(earAngleL, sampleRate, cMs);
        hsR.set(earAngleR, sampleRate, cMs);
    }

    // Processes mono input into full binaural stereo (head-shadow + fractional ITD).
    inline void processMonoAdd(float monoIn, float gain, float& outL, float& outR) noexcept {
        const float sigL = hsL.process(monoIn);
        const float sigR = hsR.process(monoIn);
        bufL[writeIdx] = sigL;
        bufR[writeIdx] = sigR;

        curDelayL += (tgtDelayL - curDelayL) * 0.005f;
        curDelayR += (tgtDelayR - curDelayR) * 0.005f;

        outL += readFrac(bufL, curDelayL) * gain;
        outR += readFrac(bufR, curDelayR) * gain;
        writeIdx = (writeIdx + 1) & DelayMask;
    }

    // Applies subtle binaural ITD + head-shadow steering to an already-stereo diffuse bed (e.g. ocean).
    inline void processStereoInPlace(float& l, float& r) noexcept {
        bufL[writeIdx] = hsL.process(l);
        bufR[writeIdx] = hsR.process(r);
        curDelayL += (tgtDelayL - curDelayL) * 0.002f;
        curDelayR += (tgtDelayR - curDelayR) * 0.002f;
        l = readFrac(bufL, curDelayL);
        r = readFrac(bufR, curDelayR);
        writeIdx = (writeIdx + 1) & DelayMask;
    }

private:
    [[nodiscard]] inline float readFrac(const std::array<float, DelaySize>& buf, float delaySamples) const noexcept {
        const float d = std::clamp(delaySamples, 0.0f, float(DelaySize - 2));
        const size_t i0 = static_cast<size_t>(d);
        const float frac = d - float(i0);
        const float s0 = buf[(writeIdx - i0) & DelayMask];
        const float s1 = buf[(writeIdx - i0 - 1) & DelayMask];
        return s0 + (s1 - s0) * frac;
    }
};

} // namespace derivean::audio
