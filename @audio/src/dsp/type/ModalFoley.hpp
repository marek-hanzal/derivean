#pragma once

#include "dsp/type/BinauralPanner.hpp"
#include "dsp/type/NoiseOsc.hpp"
#include "dsp/type/SvfFilter.hpp"
#include "voxel/constant/Materials.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::audio {

// FoleyAutomatic physically-based modal impact synthesis (van den Doel, Kry & Pai 2001):
// Derives modal eigenfrequencies, decay rates, and granular surface-scrape noise directly from
// DeRivean's 43 physical material definitions (density, load support stiffness, roughness, phase).
// Fixed 12-voice 4-mode bank with Brown & Duda (1998) binaural spatialization; zero heap allocs.
// See docs/credits/audio.md (van den Doel, Kry & Pai 2001).
struct ModalMaterialProfile {
    float baseFreqHz{420.0f};   // fundamental eigenmode (Hz)
    float decayRate{24.0f};     // modal damping rate (1/s): low = ringing granite/ice, high = dull soil/snow
    float modalShare{0.65f};    // resonant modal ring vs granular crunch/scrape noise
    float noiseCutoffHz{1800.0f};
    float noiseQ{1.1f};
};

[[nodiscard]] inline ModalMaterialProfile profileForMaterial(Material mat) noexcept {
    const size_t idx = static_cast<size_t>(mat);
    if (idx >= sim::MaterialCount || mat == Material::Air) {
        return {320.0f, 38.0f, 0.35f, 1600.0f, 0.9f};
    }
    const sim::MaterialDefinition& def = *sim::MaterialDefinitions[idx];
    const float rho = std::clamp(def.density, 150.0f, 8500.0f);
    const float rough = std::clamp(def.roughness, 0.05f, 1.0f);

    // Special natural covers with distinct acoustic texture: snow & ice.
    if (mat == Material::Snow) {
        return {210.0f, 68.0f, 0.14f, 1450.0f, 0.75f}; // soft crystalline snow crunch
    }
    if (mat == Material::Ice) {
        return {1180.0f, 14.0f, 0.82f, 3400.0f, 1.5f}; // crisp glassy glacial ring
    }

    if (def.phase == sim::Phase::Liquid || def.phase == sim::Phase::Gas) {
        // Liquids and gases never ring like solid stone; damped broadband splash/thud fallback only.
        return {160.0f, 58.0f, 0.0f, 950.0f, 0.70f};
    }

    if (def.phase == sim::Phase::Granular) {
        // Loose sand, gravel, soil, silt, regolith, till: heavily damped low thud + gritty broadband crunch.
        const float coarse = (mat == Material::Gravel) ? 1.35f : (mat == Material::Sand ? 1.15f : 0.85f);
        return {
            std::clamp(180.0f + 160.0f * coarse, 150.0f, 440.0f),
            std::clamp(48.0f + 22.0f * rough, 42.0f, 75.0f),
            0.22f,
            std::clamp(1300.0f + 1900.0f * rough * coarse, 900.0f, 4200.0f),
            0.95f,
        };
    }

    // Solid rock / mineral: elastic stiffness & longitudinal wave speed scale with compressiveStrength / density,
    // while internal damping grows with porosity (dense crystalline granite/basalt ring brighter than porous chalk/clay).
    const float strengthNorm = std::clamp(std::sqrt(std::max(def.compressiveStrength, 1.0f) / (rho * 0.001f)) / 10.5f, 0.0f, 1.0f);
    const float solidity = std::clamp(1.0f - def.porosity * 1.4f, 0.20f, 1.0f);
    const float hardness = std::clamp(strengthNorm * (0.45f + 0.55f * solidity), 0.0f, 1.0f);
    return {
        std::clamp(260.0f + 980.0f * hardness, 240.0f, 1380.0f),
        std::clamp(48.0f - 32.0f * hardness, 12.0f, 52.0f),
        std::clamp(0.36f + 0.46f * hardness, 0.30f, 0.85f),
        std::clamp(1400.0f + 2200.0f * (0.4f + 0.6f * rough), 1000.0f, 4500.0f),
        1.15f + 0.45f * hardness,
    };
}

struct ModalFoleyBank {
    static constexpr size_t MaxVoices = 12;
    static constexpr size_t ModeCount = 4;

    struct Voice {
        bool active{false};
        std::array<float, ModeCount> phase{};
        std::array<float, ModeCount> omega{};
        std::array<float, ModeCount> amp{};
        std::array<float, ModeCount> decay{};
        float noiseAmp{0.0f};
        float noiseDecay{0.995f};
        float gain{0.0f};
        SvfFilter noiseFilter{};
        BinauralHead head{};

        [[nodiscard]] float currentLevel() const noexcept {
            if (!active) return 0.0f;
            float peak = noiseAmp;
            for (float a : amp) peak = std::max(peak, a);
            return peak * gain;
        }

        void start(Material mat, float energy01, float sizeScale, float azimuthRad,
                   float sampleRate, float cMs, NoiseOsc& rng) noexcept {
            if (!std::isfinite(sampleRate) || sampleRate <= 100.0f
                || !std::isfinite(energy01) || !std::isfinite(sizeScale)
                || !std::isfinite(azimuthRad)) {
                return;
            }
            if (!std::isfinite(cMs) || cMs < 50.0f) cMs = 343.0f;

            const ModalMaterialProfile prof = profileForMaterial(mat);
            // Larger objects (collapses) resonate lower; small footsteps/chippings higher (scale ~1/L).
            const float invSize = std::clamp(1.0f / std::max(sizeScale, 0.35f), 0.32f, 1.65f);
            const float jitter = 0.90f + 0.20f * (0.5f * (rng.white() + 1.0f));
            const float f0 = std::clamp(prof.baseFreqHz * invSize * jitter, 65.0f, 3800.0f);

            // Inharmonic natural stone/mineral mode ratios (van den Doel et al. 2001).
            constexpr float kRatios[ModeCount] = {1.0f, 1.58f, 2.31f, 3.17f};
            constexpr float kWeights[ModeCount] = {0.55f, 0.34f, 0.22f, 0.14f};
            const float twoPiOverSr = 6.283185307179586f / sampleRate;

            for (size_t m = 0; m < ModeCount; ++m) {
                const float fm = std::min(sampleRate * 0.40f, f0 * kRatios[m] * (0.97f + 0.06f * (0.5f * (rng.white() + 1.0f))));
                phase[m] = 0.0f;
                omega[m] = fm * twoPiOverSr;
                amp[m] = kWeights[m] * prof.modalShare;
                // Higher eigenmodes damp faster: d_m = d_0 * ratio^0.65.
                const float dm = prof.decayRate * std::pow(kRatios[m], 0.65f) / std::clamp(sizeScale, 0.6f, 2.2f);
                decay[m] = std::exp(-dm / sampleRate);
            }

            // Granular impact/crunch transient noise burst.
            noiseAmp = (1.0f - 0.55f * prof.modalShare) * 0.85f;
            const float noiseMs = (prof.modalShare < 0.30f) ? (42.0f * std::clamp(sizeScale, 0.7f, 1.8f)) : 18.0f;
            noiseDecay = std::exp(-1000.0f / (noiseMs * sampleRate));
            noiseFilter.reset();
            noiseFilter.set(prof.noiseCutoffHz * (0.85f + 0.30f * (0.5f * (rng.white() + 1.0f))), prof.noiseQ, sampleRate);

            gain = std::clamp(energy01, 0.05f, 1.0f) * 0.42f;
            head.reset();
            head.configure(azimuthRad, sampleRate, 0.92f, cMs, true);
            active = true;
        }

        inline void renderAdd(float* interleavedStereo, size_t frames, NoiseOsc& rng) noexcept {
            if (!active) return;
            for (size_t i = 0; i < frames; ++i) {
                float sum = 0.0f;
                float maxEnv = noiseAmp;
                for (size_t m = 0; m < ModeCount; ++m) {
                    if (amp[m] > 1e-4f) {
                        sum += std::sin(phase[m]) * amp[m];
                        phase[m] += omega[m];
                        if (phase[m] > 6.2831853f) phase[m] -= 6.2831853f;
                        amp[m] *= decay[m];
                        maxEnv = std::max(maxEnv, amp[m]);
                    }
                }
                if (noiseAmp > 1e-4f) {
                    sum += noiseFilter.bandpass(rng.white()) * noiseAmp;
                    noiseAmp *= noiseDecay;
                }
                if (maxEnv < 1e-4f) {
                    active = false;
                    break;
                }
                head.processMonoAdd(sum, gain, interleavedStereo[i * 2 + 0], interleavedStereo[i * 2 + 1]);
            }
        }
    };

    std::array<Voice, MaxVoices> voices_{};
    NoiseOsc rng_{0xF01E7A01u};

    void reset() noexcept {
        for (auto& v : voices_) v.active = false;
    }

    void trigger(Material mat, float energy01, float sizeScale, float azimuthRad,
                 float sampleRate, float cMs) noexcept {
        size_t slot = MaxVoices;
        float quietest = 1e9f;
        for (size_t i = 0; i < MaxVoices; ++i) {
            if (!voices_[i].active) { slot = i; break; }
            const float cur = voices_[i].currentLevel();
            if (cur < quietest) { quietest = cur; slot = i; }
        }
        if (slot < MaxVoices) {
            voices_[slot].start(mat, energy01, sizeScale, azimuthRad, sampleRate, cMs, rng_);
        }
    }

    void renderAdd(float* interleavedStereo, size_t frames) noexcept {
        for (auto& v : voices_) {
            if (v.active) v.renderAdd(interleavedStereo, frames, rng_);
        }
    }
};

} // namespace derivean::audio
