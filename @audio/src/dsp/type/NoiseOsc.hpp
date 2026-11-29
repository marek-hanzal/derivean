// Cohesive procedural aeroacoustics & noise generator (~285 lines):
// Kellet (1999) pink noise, Kaimal (1972) 3-band boundary-layer wind turbulence, Selfridge et al. (2018)
// Strouhal Aeolian canyon singing, binaural tornado swirl texture, and Laine (2016) auroral TIL crackles.
#pragma once

#include "dsp/type/BinauralPanner.hpp"
#include "dsp/type/SvfFilter.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::audio {

// Fast deterministic PRNG + Paul Kellet (1999) pink noise filter + leaky brown noise integrator.
// See docs/credits/audio.md (Kellet 1999).
struct NoiseOsc {
    uint32_t state{0x9E3779B9u};
    float b0{}, b1{}, b2{}, b3{}, b4{}, b5{}, b6{};
    float brown{};

    [[nodiscard]] inline float white() noexcept {
        uint32_t x = state;
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        state = x;
        return (static_cast<float>(x >> 8) * (1.0f / 8388608.0f)) - 1.0f;
    }

    [[nodiscard]] inline float pink() noexcept {
        const float w = white();
        b0 = 0.99886f * b0 + w * 0.0555179f;
        b1 = 0.99332f * b1 + w * 0.0750759f;
        b2 = 0.96900f * b2 + w * 0.1538520f;
        b3 = 0.86650f * b3 + w * 0.3104856f;
        b4 = 0.55000f * b4 + w * 0.5329522f;
        b5 = -0.7616f * b5 - w * 0.0168980f;
        const float out = (b0 + b1 + b2 + b3 + b4 + b5 + b6 + w * 0.5362f) * 0.11f;
        b6 = w * 0.115926f;
        if (std::abs(b0) < 1e-20f) b0 = 0.0f;
        if (std::abs(b1) < 1e-20f) b1 = 0.0f;
        if (std::abs(b2) < 1e-20f) b2 = 0.0f;
        return out;
    }

    [[nodiscard]] inline float brownNoise() noexcept {
        brown = (brown + white() * 0.032f) * 0.992f;
        if (std::abs(brown) < 1e-20f) brown = 0.0f;
        return brown * 2.2f;
    }
};

// Physically informed atmospheric aeroacoustics synthesizer:
// 1. Kaimal et al. (1972) surface-layer turbulence spectrum S(f) ~ n / (1 + 33n)^(5/3) with n = f*z/U
//    approximated by a 3-band spectral cascade driven by real wind speed U (m/s) and height AGL z (m).
// 2. Selfridge, Reiss, Avital & Tang (2018) Strouhal Aeolian tones (f_shed = 0.20 * U_eff / d)
//    singing over canyon rims and rocky ridges with pitch tracking instantaneous gust velocity.
// 3. Binaural 3D Supercell Tornado vortex roar (Brown & Duda 1998 ITD + head shadow) & dust saltation.
// See docs/credits/audio.md (Kaimal et al. 1972; Selfridge et al. 2018; Brown & Duda 1998).
struct ProceduralAtmosphere {
    NoiseOsc oscL{0x13579BDFu};
    NoiseOsc oscR{0x2468ACE1u};
    NoiseOsc gustRng{0xCAFEBABEu};

    SvfFilter windLpL{}, windLpR{};
    SvfFilter gustBpL{}, gustBpR{};
    SvfFilter aeolian1L{}, aeolian1R{};
    SvfFilter aeolian2L{}, aeolian2R{};
    SvfFilter dustBpL{}, dustBpR{};
    SvfFilter tornadoLp{}, tornadoBp{};
    SvfFilter auroraBpL{}, auroraBpR{};
    BinauralHead tornadoHead{};

    // Kaimal (1972) 3-octave boundary-layer turbulence modes (macro swell, inertial -5/3, micro eddy)
    float kaimalMacro{0.0f};
    float kaimalInertial{0.0f};
    float kaimalMicro{0.0f};
    float gustSweep{0.0f};
    float vortexPhase{0.0f};
    float auroraEnvL{0.0f};
    float auroraEnvR{0.0f};

    float liveGustGain{0.75f};
    float liveGustPanL{1.0f};
    float liveGustPanR{1.0f};

    float curWindNorm{0.0f};
    float curWindMs{0.0f};
    float curWindGain{0.0f};
    float curHurricane{0.0f};
    float curEnclosure{0.0f};
    float curDustGain{0.0f};
    float curDust01{0.0f};
    float curTornadoGain{0.0f};
    float curAuroraGain{0.0f};

    void init(float sampleRate) noexcept {
        windLpL.reset(); windLpR.reset();
        gustBpL.reset(); gustBpR.reset();
        aeolian1L.reset(); aeolian1R.reset();
        aeolian2L.reset(); aeolian2R.reset();
        dustBpL.reset(); dustBpR.reset();
        tornadoLp.reset(); tornadoBp.reset();
        auroraBpL.reset(); auroraBpR.reset();
        tornadoHead.reset();

        windLpL.set(280.0f, 0.707f, sampleRate);
        windLpR.set(280.0f, 0.707f, sampleRate);
        gustBpL.set(520.0f, 2.0f, sampleRate);
        gustBpR.set(560.0f, 2.0f, sampleRate);
        aeolian1L.set(340.0f, 9.5f, sampleRate);
        aeolian1R.set(355.0f, 9.5f, sampleRate);
        aeolian2L.set(620.0f, 11.0f, sampleRate);
        aeolian2R.set(645.0f, 11.0f, sampleRate);
        dustBpL.set(2600.0f, 0.85f, sampleRate);
        dustBpR.set(2900.0f, 0.85f, sampleRate);
        tornadoLp.set(95.0f, 1.1f, sampleRate);
        tornadoBp.set(220.0f, 1.8f, sampleRate);
        auroraBpL.set(5200.0f, 1.6f, sampleRate);
        auroraBpR.set(6100.0f, 1.6f, sampleRate);

        kaimalMacro = kaimalInertial = kaimalMicro = gustSweep = 0.0f;
        auroraEnvL = auroraEnvR = 0.0f;
        liveGustGain = 0.75f;
        liveGustPanL = liveGustPanR = 1.0f;
        curWindNorm = curWindMs = curWindGain = curHurricane = curEnclosure = 0.0f;
        curDustGain = curDust01 = curTornadoGain = curAuroraGain = 0.0f;
    }

    // Updates Kaimal (1972) turbulence cascade, Strouhal Aeolian tones, and binaural tornado orientation.
    void configureBlock(float targetWindNorm, float targetWindMs, float aglMeters,
                        float targetHurricane, float targetEnclosure,
                        float dust01, float tornadoGain, float tornadoAzimuthRad,
                        float blockSec, float sampleRate, float cMs) noexcept {
        if (!std::isfinite(targetWindNorm)) targetWindNorm = 0.0f;
        if (!std::isfinite(targetWindMs)) targetWindMs = 0.0f;
        if (!std::isfinite(aglMeters)) aglMeters = 2.0f;
        if (!std::isfinite(targetHurricane)) targetHurricane = 0.0f;
        if (!std::isfinite(targetEnclosure)) targetEnclosure = 0.0f;
        if (!std::isfinite(dust01)) dust01 = 0.0f;
        if (!std::isfinite(tornadoGain)) tornadoGain = 0.0f;
        if (!std::isfinite(tornadoAzimuthRad)) tornadoAzimuthRad = 0.0f;
        const float blockAlpha = 1.0f - std::exp(-blockSec / 0.55f);
        curWindNorm += (targetWindNorm - curWindNorm) * blockAlpha;
        curWindMs += (std::max(0.0f, targetWindMs) - curWindMs) * blockAlpha;
        curHurricane += (targetHurricane - curHurricane) * blockAlpha;
        curEnclosure += (targetEnclosure - curEnclosure) * blockAlpha;
        curDust01 += (std::clamp(dust01, 0.0f, 1.0f) - curDust01) * blockAlpha;

        // Kaimal (1972) characteristic spectral knee frequency f0 = U / (33 * z), clamped for smooth boundary-layer feel.
        const float zEff = std::clamp(aglMeters, 2.0f, 160.0f);
        const float uEff = std::max(1.0f, curWindMs + curHurricane * 24.0f);
        const float f0 = std::clamp(uEff / (33.0f * zEff), 0.035f, 0.45f);

        // 3-mode spectral cascade approximating n / (1 + 33n)^(5/3) energy distribution across octaves.
        const float dt1 = std::min(0.4f, blockSec * f0 * 2.2f);
        const float dt2 = std::min(0.5f, blockSec * f0 * 7.5f);
        const float dt3 = std::min(0.6f, blockSec * f0 * 22.0f);
        const float dtSweep = std::min(0.4f, blockSec * 0.30f);
        kaimalMacro    += (-kaimalMacro    * dt1) + gustRng.white() * std::sqrt(dt1) * 1.05f;
        kaimalInertial += (-kaimalInertial * dt2) + gustRng.white() * std::sqrt(dt2) * 0.78f;
        kaimalMicro    += (-kaimalMicro    * dt3) + gustRng.white() * std::sqrt(dt3) * 0.45f;
        gustSweep      += (-gustSweep * dtSweep) + gustRng.white() * std::sqrt(dtSweep) * 0.65f;

        kaimalMacro    = std::clamp(kaimalMacro, -1.25f, 1.45f);
        kaimalInertial = std::clamp(kaimalInertial, -1.1f, 1.25f);
        kaimalMicro    = std::clamp(kaimalMicro, -0.9f, 1.0f);
        gustSweep      = std::clamp(gustSweep, -1.0f, 1.0f);

        // Asymmetric natural gust envelope: quiet lulls (~0.30x) up to sweeping gusts (~1.60x).
        const float gustNorm = std::clamp(0.44f + 0.34f * kaimalMacro + 0.16f * kaimalInertial + 0.08f * kaimalMicro, 0.04f, 1.0f);
        liveGustGain = 0.30f + 1.32f * std::pow(gustNorm, 1.40f);
        const float sweepBias = gustSweep * 0.25f;
        liveGustPanL = 1.0f - sweepBias;
        liveGustPanR = 1.0f + sweepBias;

        // Open plain: airy broad wind; canyon/gorge: darker base + Selfridge/Strouhal Aeolian vortex tones!
        const float openAirLp = 125.0f + (560.0f * curWindNorm + 580.0f * curHurricane) * (0.42f + 0.98f * gustNorm);
        const float lpHz = openAirLp * (1.0f - 0.36f * curEnclosure);
        windLpL.set(lpHz, 0.72f + 0.18f * curEnclosure, sampleRate);
        windLpR.set(lpHz * 1.05f, 0.72f + 0.18f * curEnclosure, sampleRate);

        const float bpHz = (230.0f + 760.0f * gustNorm * (0.35f + 0.65f * curWindNorm + 0.45f * curHurricane))
            * (1.0f - 0.25f * curEnclosure);
        const float bpQ = 1.80f + 1.35f * curHurricane + 2.10f * curEnclosure;
        gustBpL.set(bpHz, bpQ, sampleRate);
        gustBpR.set(bpHz * 1.08f, bpQ, sampleRate);

        // Selfridge et al. (2018) Strouhal Aeolian tones: f_shed = 0.20 * U_inst / d
        // Two rock-edge acoustic length scales (d1 = 0.0095 m, d2 = 0.0052 m) whose pitch tracks live gusts.
        const float uInst = uEff * (0.45f + 0.95f * gustNorm);
        const float fShed1 = std::clamp(0.20f * uInst / 0.0095f, 180.0f, 1250.0f);
        const float fShed2 = std::clamp(0.20f * uInst / 0.0052f, 320.0f, 2200.0f);
        const float aeolQ = std::clamp(4.5f + 5.2f * curEnclosure + 1.8f * curHurricane, 4.5f, 11.0f);
        aeolian1L.set(fShed1, aeolQ, sampleRate);
        aeolian1R.set(fShed1 * 1.045f, aeolQ, sampleRate);
        aeolian2L.set(fShed2, std::min(11.8f, aeolQ * 1.08f), sampleRate);
        aeolian2R.set(fShed2 * 1.06f, std::min(11.8f, aeolQ * 1.08f), sampleRate);

        const float dustHz = 1800.0f + 2100.0f * curDust01 * (0.55f + 0.65f * gustNorm);
        dustBpL.set(dustHz, 0.9f, sampleRate);
        dustBpR.set(dustHz * 1.06f, 0.9f, sampleRate);

        vortexPhase += blockSec * 2.4f;
        if (vortexPhase > 628.318f) vortexPhase -= 628.318f;
        if (tornadoGain > 0.001f) {
            const float vMod = 1.0f + 0.22f * std::sin(vortexPhase);
            tornadoLp.set(82.0f * vMod, 1.35f, sampleRate);
            tornadoBp.set(190.0f * vMod, 2.2f, sampleRate);
            tornadoHead.configure(tornadoAzimuthRad, sampleRate, 0.95f, cMs);
        }
    }

    inline void processSample(float targetWindGain, float targetDustGain, float targetTornadoGain,
                              float targetAuroraGain, float envSmooth, float& outL, float& outR) noexcept {
        if (!std::isfinite(targetWindGain)) targetWindGain = 0.0f;
        if (!std::isfinite(targetDustGain)) targetDustGain = 0.0f;
        if (!std::isfinite(targetTornadoGain)) targetTornadoGain = 0.0f;
        if (!std::isfinite(targetAuroraGain)) targetAuroraGain = 0.0f;
        curWindGain += (targetWindGain - curWindGain) * envSmooth;
        curDustGain += (targetDustGain - curDustGain) * envSmooth;
        curTornadoGain += (targetTornadoGain - curTornadoGain) * envSmooth;
        curAuroraGain += (targetAuroraGain - curAuroraGain) * envSmooth;
        if (curWindGain < 1e-6f && targetWindGain < 1e-6f) curWindGain = 0.0f;
        if (curDustGain < 1e-6f && targetDustGain < 1e-6f) curDustGain = 0.0f;
        if (curAuroraGain < 1e-6f && targetAuroraGain < 1e-6f) curAuroraGain = 0.0f;

        if (curWindGain > 0.0005f) {
            const float pL = oscL.pink();
            const float pR = oscR.pink();
            const float gL = gustBpL.bandpass(pL) * (0.26f + 0.50f * curHurricane + 0.28f * curEnclosure);
            const float gR = gustBpR.bandpass(pR) * (0.26f + 0.50f * curHurricane + 0.28f * curEnclosure);
            float wL = windLpL.lowpass(pL) * (0.76f - 0.16f * curEnclosure) + gL;
            float wR = windLpR.lowpass(pR) * (0.76f - 0.16f * curEnclosure) + gR;

            // Aeolian vortex singing around cliffs/canyons & in strong gales (Strouhal pitch tracks gusts).
            const float aeolAmp = std::clamp(curEnclosure * 0.22f + curHurricane * 0.18f, 0.0f, 0.34f)
                * std::clamp((curWindNorm - 0.12f) / 0.88f, 0.0f, 1.0f);
            if (aeolAmp > 0.002f) {
                wL += (aeolian1L.bandpass(pL) * 0.72f + aeolian2L.bandpass(pL) * 0.28f) * aeolAmp;
                wR += (aeolian1R.bandpass(pR) * 0.72f + aeolian2R.bandpass(pR) * 0.28f) * aeolAmp;
            }
            const float wg = curWindGain * liveGustGain;
            outL += wL * wg * liveGustPanL;
            outR += wR * wg * liveGustPanR;
        }
        if (curDustGain > 0.0005f) {
            const float dg = curDustGain * (0.55f + 0.55f * liveGustGain);
            outL += dustBpL.bandpass(oscL.white()) * dg * 0.24f * liveGustPanL;
            outR += dustBpR.bandpass(oscR.white()) * dg * 0.24f * liveGustPanR;
        }
        if (curTornadoGain > 0.0005f) {
            const float raw = oscL.brownNoise() * 0.75f + oscR.pink() * 0.30f;
            const float roar = tornadoLp.lowpass(raw) * 0.65f + tornadoBp.bandpass(raw) * 0.35f;
            tornadoHead.processMonoAdd(roar, curTornadoGain, outL, outR);
        } else if (targetTornadoGain <= 0.0005f && curTornadoGain > 0.0f) {
            curTornadoGain = 0.0f;
            tornadoHead.reset();
            tornadoLp.reset();
            tornadoBp.reset();
        }
        // Laine (2016) Auroral Acoustics: sparse, hushed high-frequency TIL electrostatic micro-crackles
        // overhead during intense calm-night geomagnetic storms (~2-5 bursts/sec stereo, -30 dBFS whispers).
        if (curAuroraGain > 0.0005f) {
            const float r1 = oscL.white();
            if (r1 > 0.99990f) auroraEnvL = 0.65f + 0.35f * std::abs(oscR.white());
            const float r2 = oscR.white();
            if (r2 > 0.99990f) auroraEnvR = 0.65f + 0.35f * std::abs(oscL.white());
            if (auroraEnvL > 1e-5f) {
                outL += auroraBpL.bandpass(r1) * auroraEnvL * curAuroraGain;
                auroraEnvL *= 0.982f;
            } else {
                auroraEnvL = 0.0f;
            }
            if (auroraEnvR > 1e-5f) {
                outR += auroraBpR.bandpass(r2) * auroraEnvR * curAuroraGain;
                auroraEnvR *= 0.982f;
            } else {
                auroraEnvR = 0.0f;
            }
        }
    }
};

} // namespace derivean::audio
