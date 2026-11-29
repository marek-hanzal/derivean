#pragma once

#include "voxel/type/Grid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::audio {

struct StereoPan {
    float left{0.70710678f};
    float right{0.70710678f};
};

// Speed of sound in humid air (m/s), following ideal-gas temperature scaling plus
// Cramer (1993) water-vapour mole-fraction correction (~+0.34% at 100% RH near 20 °C).
// See docs/credits/audio.md (Cramer 1993).
[[nodiscard]] inline double speedOfSound(double tempC, double humidity01) noexcept {
    if (!std::isfinite(tempC)) tempC = 15.0;
    if (!std::isfinite(humidity01)) humidity01 = 0.5;
    const double t = std::clamp(tempC, -80.0, 80.0);
    const double h = std::clamp(humidity01, 0.0, 1.0);
    const double dry = 331.3 * std::sqrt(1.0 + t / 273.15);
    return dry * (1.0 + 0.0034 * h);
}

// Geometric spherical spreading gain with near-field reference radius and smooth far horizon taper.
[[nodiscard]] inline float distanceGain(double distanceMeters, double referenceMeters, double maxMeters) noexcept {
    if (!std::isfinite(distanceMeters) || !std::isfinite(referenceMeters) || !std::isfinite(maxMeters)) return 0.0f;
    if (referenceMeters <= 0.0 || maxMeters <= referenceMeters || distanceMeters >= maxMeters) return 0.0f;
    const double d = std::max(distanceMeters, referenceMeters);
    const double inv = referenceMeters / d;
    const double farT = std::clamp((distanceMeters - maxMeters * 0.72) / (maxMeters * 0.28), 0.0, 1.0);
    const double taper = 1.0 - farT * farT * (3.0 - 2.0 * farT);
    return static_cast<float>(std::clamp(inv * taper, 0.0, 1.0));
}

// Exact ISO 9613-1:1993 atmospheric absorption coefficient alpha(f) in dB/m from temperature (C),
// relative humidity (0..1), and atmospheric pressure (Pa) via O2 and N2 molecular relaxation.
// See docs/credits/audio.md (ISO 9613-1:1993).
[[nodiscard]] inline double iso9613AlphaDbPerMeter(double freqHz, double humidity01, double tempC, double pressurePa = 101325.0) noexcept {
    if (!std::isfinite(freqHz) || freqHz <= 0.0) return 0.0;
    const double T = std::clamp(std::isfinite(tempC) ? tempC : 15.0, -70.0, 60.0) + 273.15;
    const double T0 = 293.15;
    const double T01 = 273.16;
    const double pr = 101325.0;
    const double pa = std::clamp(std::isfinite(pressurePa) && pressurePa > 1000.0 ? pressurePa : pr, 5000.0, 200000.0);
    const double rhPct = std::clamp(std::isfinite(humidity01) ? humidity01 * 100.0 : 50.0, 1.0, 100.0);

    // Saturation vapour pressure ratio psat/pr (ISO 9613-1 Annex B) and molar water vapour concentration h (%).
    const double C = -6.8346 * std::pow(T01 / T, 1.261) + 4.6151;
    const double psatRatio = std::pow(10.0, C);
    const double h = rhPct * psatRatio / (pa / pr);

    const double prRatio = pa / pr;
    const double trRatio = T / T0;

    // Oxygen and nitrogen relaxation frequencies (Hz), ISO 9613-1 Eq. (3)-(4).
    const double frO = prRatio * (24.0 + 4.04e4 * h * ((0.02 + h) / (0.391 + h)));
    const double frN = prRatio * std::pow(trRatio, -0.5)
        * (9.0 + 280.0 * h * std::exp(-4.170 * (std::pow(trRatio, -1.0 / 3.0) - 1.0)));

    const double f2 = freqHz * freqHz;
    const double classical = 1.84e-11 * (1.0 / prRatio) * std::sqrt(trRatio);
    const double oxygen = 0.01275 * std::exp(-2239.1 / T) / (frO + f2 / frO);
    const double nitrogen = 0.1068 * std::exp(-3352.0 / T) / (frN + f2 / frN);

    return 8.686 * f2 * (classical + std::pow(trRatio, -2.5) * (oxygen + nitrogen));
}

// Equivalent 2-pole low-pass cutoff (Hz) where ISO 9613-1 molecular absorption reaches -4.5 dB
// over `distanceMeters`. Captures exact altitude pressure, temperature, and humidity effects.
[[nodiscard]] inline float airAbsorptionCutoffHz(double distanceMeters, double humidity01,
                                                 double tempC, double pressurePa = 101325.0) noexcept {
    const double d = std::max(0.0, std::isfinite(distanceMeters) ? distanceMeters : 0.0);
    if (d < 8.0) return 19500.0f;
    // Fast 8-step bisection in log-frequency [140 Hz, 19500 Hz] for exact alpha(fc) * d = 4.5 dB.
    double lo = std::log(140.0);
    double hi = std::log(19500.0);
    if (iso9613AlphaDbPerMeter(19500.0, humidity01, tempC, pressurePa) * d <= 4.5) return 19500.0f;
    if (iso9613AlphaDbPerMeter(140.0, humidity01, tempC, pressurePa) * d >= 4.5) return 140.0f;
    for (int i = 0; i < 8; ++i) {
        const double mid = 0.5 * (lo + hi);
        const double attDb = iso9613AlphaDbPerMeter(std::exp(mid), humidity01, tempC, pressurePa) * d;
        if (attDb > 4.5) hi = mid;
        else lo = mid;
    }
    return static_cast<float>(std::clamp(std::exp(0.5 * (lo + hi)), 140.0, 19500.0));
}

// Maekawa (1968) terrain barrier diffraction: given excess path length delta (m) over an intervening
// cliff/dune/ridge, returns the low-pass cutoff (Hz) where Fresnel diffraction reaches N = 0.35 (A ~= 10 dB).
// Smoothly saturates at 19500 Hz for tiny deltas (no discontinuous step) while shadowing surf foam over cliffs.
// See docs/credits/audio.md (Maekawa 1968).
[[nodiscard]] inline float maekawaBarrierCutoffHz(double deltaMeters, double cMs = 343.0) noexcept {
    if (!std::isfinite(deltaMeters) || deltaMeters <= 1e-4) return 19500.0f;
    const double c = std::clamp(std::isfinite(cMs) ? cMs : 343.0, 250.0, 420.0);
    const double fc = (0.35 * c) / (2.0 * deltaMeters);
    return static_cast<float>(std::clamp(fc, 160.0, 19500.0));
}

// Maekawa (1968) broadband diffraction attenuation factor (linear 0..1) evaluated at 250 Hz reference.
[[nodiscard]] inline float maekawaBarrierGain(double deltaMeters, double cMs = 343.0) noexcept {
    if (!std::isfinite(deltaMeters) || deltaMeters <= 1e-4) return 1.0f;
    const double c = std::clamp(std::isfinite(cMs) ? cMs : 343.0, 250.0, 420.0);
    const double fresnelN = (2.0 * deltaMeters * 250.0) / c;
    const double lossDb = std::max(0.0, 10.0 * std::log10(3.0 + 20.0 * fresnelN) - 4.7712125); // 0 dB at N=0
    return static_cast<float>(std::clamp(std::pow(10.0, -lossDb / 20.0), 0.18, 1.0));
}

// Signed horizontal azimuth angle theta in [-pi/2, +pi/2] (+ = right ear, - = left ear)
// in DeRivean's right-handed ENU frame (+X = East, +Y = Up, +Z = South; yaw = 0 faces -Z North).
// Matches @render/src/camera/fn/Camera.cpp:38-40.
[[nodiscard]] inline float spatialAzimuthRad(const Position& listenerEye, float listenerYaw, const Position& sourcePos) noexcept {
    const double dx = sourcePos[0] - listenerEye[0];
    const double dy = sourcePos[1] - listenerEye[1];
    const double dz = sourcePos[2] - listenerEye[2];
    const double len = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (len < 1e-4) return 0.0f;
    const double rx = std::cos(double(listenerYaw));
    const double rz = -std::sin(double(listenerYaw));
    const double sinTheta = std::clamp((dx * rx + dz * rz) / len, -1.0, 1.0);
    return static_cast<float>(std::asin(sinTheta));
}

// Equal-power stereo panning derived from spatialAzimuthRad.
[[nodiscard]] inline StereoPan spatialPan(const Position& listenerEye, float listenerYaw, const Position& sourcePos) noexcept {
    const float theta = spatialAzimuthRad(listenerEye, listenerYaw, sourcePos);
    const double pan = std::sin(double(theta)) * 0.85;
    const double angle = (pan + 1.0) * 0.25 * 3.14159265358979323846;
    return {static_cast<float>(std::cos(angle)), static_cast<float>(std::sin(angle))};
}

} // namespace derivean::audio
