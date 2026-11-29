#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::audio {

// Lightweight 4-line stereo Feedback Delay Network (FDN) modelling rocky canyon wall reflections
// and stone overhang/cave reverberation (Stautner & Puckette 1982; Jot & Chaigne 1991).
// Fixed compile-time buffers (~74 KB), zero heap allocations, subnormal-safe, dry in open plains.
// See docs/credits/audio.md (Stautner & Puckette 1982; Jot & Chaigne 1991).
struct CanyonReverb {
    // Prime delay lengths at 48 kHz: ~53 ms, 79 ms, 113 ms, 151 ms (canyon reflection spacing).
    static constexpr size_t D0 = 2543;
    static constexpr size_t D1 = 3793;
    static constexpr size_t D2 = 5419;
    static constexpr size_t D3 = 7247;

    std::array<float, D0> buf0{};
    std::array<float, D1> buf1{};
    std::array<float, D2> buf2{};
    std::array<float, D3> buf3{};
    size_t idx0{}, idx1{}, idx2{}, idx3{};
    float lp0{}, lp1{}, lp2{}, lp3{};
    float curWet{0.0f};

    void reset() noexcept {
        buf0.fill(0.0f);
        buf1.fill(0.0f);
        buf2.fill(0.0f);
        buf3.fill(0.0f);
        idx0 = idx1 = idx2 = idx3 = 0;
        lp0 = lp1 = lp2 = lp3 = 0.0f;
        curWet = 0.0f;
    }

    inline void processBlock(float* interleavedStereo, size_t frames,
                             float targetWet, float feedback01, float damp01,
                             float smoothCoeff) noexcept {
        if (!std::isfinite(targetWet)) targetWet = 0.0f;
        if (!std::isfinite(feedback01)) feedback01 = 0.45f;
        if (!std::isfinite(damp01)) damp01 = 0.45f;
        const float tgtWet = std::clamp(targetWet, 0.0f, 0.45f);
        if (curWet < 1e-4f && tgtWet < 1e-4f) {
            if (curWet > 0.0f) reset();
            return;
        }
        // Hadamard-normalized feedback gain strictly < 0.5 per row -> unconditionally stable.
        const float fb = std::clamp(feedback01, 0.15f, 0.78f) * 0.5f;
        const float damp = std::clamp(damp01, 0.15f, 0.85f);
        const float keep = 1.0f - damp;

        for (size_t i = 0; i < frames; ++i) {
            curWet += (tgtWet - curWet) * smoothCoeff;
            const float inL = std::isfinite(interleavedStereo[i * 2 + 0]) ? interleavedStereo[i * 2 + 0] : 0.0f;
            const float inR = std::isfinite(interleavedStereo[i * 2 + 1]) ? interleavedStereo[i * 2 + 1] : 0.0f;

            // Read delayed taps & apply per-line stone-absorption low-pass damping.
            lp0 = lp0 * damp + buf0[idx0] * keep;
            lp1 = lp1 * damp + buf1[idx1] * keep;
            lp2 = lp2 * damp + buf2[idx2] * keep;
            lp3 = lp3 * damp + buf3[idx3] * keep;
            if (!std::isfinite(lp0) || std::abs(lp0) < 1e-20f) lp0 = 0.0f;
            if (!std::isfinite(lp1) || std::abs(lp1) < 1e-20f) lp1 = 0.0f;
            if (!std::isfinite(lp2) || std::abs(lp2) < 1e-20f) lp2 = 0.0f;
            if (!std::isfinite(lp3) || std::abs(lp3) < 1e-20f) lp3 = 0.0f;

            // Orthogonal 4x4 Hadamard mixing matrix (factor 0.5 folded into fb).
            const float a = lp0 + lp1;
            const float b = lp0 - lp1;
            const float c = lp2 + lp3;
            const float d = lp2 - lp3;

            const float inMono = (inL + inR) * 0.5f;
            buf0[idx0] = (a + c) * fb + inL * 0.65f;
            buf1[idx1] = (b + d) * fb + inR * 0.65f;
            buf2[idx2] = (a - c) * fb + inMono * 0.55f;
            buf3[idx3] = (b - d) * fb - (inL - inR) * 0.35f;

            if (++idx0 >= D0) idx0 = 0;
            if (++idx1 >= D1) idx1 = 0;
            if (++idx2 >= D2) idx2 = 0;
            if (++idx3 >= D3) idx3 = 0;

            const float wetL = (lp0 + lp2) * 0.55f;
            const float wetR = (lp1 + lp3) * 0.55f;
            interleavedStereo[i * 2 + 0] = inL + wetL * curWet;
            interleavedStereo[i * 2 + 1] = inR + wetR * curWet;
        }
    }
};

} // namespace derivean::audio
