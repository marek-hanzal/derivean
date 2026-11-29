#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::audio {

// Linear Trapezoidal Integrated State Variable Filter (Cytomic SVF, Andrew Simper 2013).
// Unconditionally stable under fast real-time cutoff modulation (e.g. diving underwater or
// sweeping distance low-pass) with simultaneous LP, BP, and HP outputs.
// See docs/credits/audio.md (Simper 2013).
struct SvfFilter {
    float g{0.5f};
    float k{1.41421356f};
    float a1{0.0f};
    float a2{0.0f};
    float a3{0.0f};
    float ic1eq{0.0f};
    float ic2eq{0.0f};

    void set(float cutoffHz, float q, float sampleRate) noexcept {
        if (!std::isfinite(sampleRate) || sampleRate <= 100.0f) sampleRate = 48000.0f;
        if (!std::isfinite(cutoffHz)) cutoffHz = 18500.0f;
        if (!std::isfinite(q)) q = 0.7071f;
        const float fc = std::clamp(cutoffHz, 20.0f, sampleRate * 0.45f);
        const float qSafe = std::clamp(q, 0.35f, 12.0f);
        g = std::tan(3.14159265358979323846f * fc / sampleRate);
        k = 1.0f / qSafe;
        a1 = 1.0f / (1.0f + g * (g + k));
        a2 = g * a1;
        a3 = g * a2;
    }

    void reset() noexcept {
        ic1eq = 0.0f;
        ic2eq = 0.0f;
    }

    struct Outputs {
        float low{};
        float band{};
        float high{};
    };

    [[nodiscard]] inline Outputs process(float v0) noexcept {
        if (!std::isfinite(v0)) v0 = 0.0f;
        const float v3 = v0 - ic2eq;
        const float v1 = a1 * ic1eq + a2 * v3;
        const float v2 = ic2eq + a2 * ic1eq + a3 * v3;
        float next1 = 2.0f * v1 - ic1eq;
        float next2 = 2.0f * v2 - ic2eq;
        // Flush subnormal floats to zero to avoid x64 denormal CPU spikes during silent decay tails.
        ic1eq = (std::abs(next1) < 1e-20f) ? 0.0f : next1;
        ic2eq = (std::abs(next2) < 1e-20f) ? 0.0f : next2;
        return {v2, v1, v0 - k * v1 - v2};
    }

    [[nodiscard]] inline float lowpass(float x) noexcept { return process(x).low; }
    [[nodiscard]] inline float bandpass(float x) noexcept { return process(x).band; }
    [[nodiscard]] inline float highpass(float x) noexcept { return process(x).high; }
};

struct StereoSvf {
    SvfFilter left{};
    SvfFilter right{};

    void set(float cutoffHz, float q, float sampleRate) noexcept {
        left.set(cutoffHz, q, sampleRate);
        right.set(cutoffHz, q, sampleRate);
    }

    void reset() noexcept {
        left.reset();
        right.reset();
    }

    inline void processLowpass(float& l, float& r) noexcept {
        l = left.lowpass(l);
        r = right.lowpass(r);
    }
};

} // namespace derivean::audio
