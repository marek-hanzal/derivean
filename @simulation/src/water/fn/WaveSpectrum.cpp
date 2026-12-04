#include "water/fn/WavesInternal.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::water {
namespace {

double intrinsicFrequency(double k, double depth) {
    return std::sqrt(Gravity * k * core::exact::tanh(k * depth));
}

double intrinsicGroupSpeed(double k, double depth) {
    const double kd = k * depth;
    const double t = core::exact::tanh(kd);
    return Gravity * (t + kd * (1.0 - t * t)) / (2.0 * std::sqrt(Gravity * k * t));
}

// Conserved absolute frequency omega = k U + sqrt(g k tanh(k d)). Only the smaller root on
// the positive absolute group-speed branch carries incoming energy past an opposing current.
// At the blocking point that root disappears (Chawla & Kirby 2002).
double propagatingWavenumber(double deepK, double omega, double depth, double current) {
    if (current <= -std::sqrt(Gravity * depth)) return 0.0;
    const auto frequency = [&](double k) { return k * current + intrinsicFrequency(k, depth); };
    double hi = deepK;
    while (frequency(hi) < omega) {
        if (intrinsicGroupSpeed(hi, depth) + current <= 0.0) {
            double lo = 0.0;
            for (int i = 0; i < 40; ++i) {
                const double mid = 0.5 * (lo + hi);
                if (intrinsicGroupSpeed(mid, depth) + current > 0.0) lo = mid;
                else hi = mid;
            }
            if (frequency(hi) <= omega) return 0.0;
            break;
        }
        hi *= 2.0;
    }
    double lo = 0.0;
    for (int i = 0; i < 40; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (frequency(mid) < omega) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

} // namespace

WaveField computeWaveField(
    const astronomy::Sky& sky,
    geometry::Vec3 ecefObserver,
    double seaLevel,
    double windX,
    double windZ,
    double waveTime,
    double seaScale,
    double pressureAnomalyPa,
    double rainMmH,
    const WaterChemistry& chemistry,
    double eqTideMean,
    const WaveForcing& forcing) {
    WaveField out;
    out.seaLevel = seaLevel;
    out.time = waveTime;
    out.phasesInitialized = true;

    const double speed = core::exact::hypot(windX, windZ);
    const WaterOptics optics = computeWaterOptics(chemistry, speed);
    out.absorption = optics.absorption;
    out.scatter = optics.scatter;

    // 1. Volume-conserving astronomical tide (wet-mask mean removed; DREV-041) + inverse barometer storm surge.
    const TideEstimate tide = computeTideEstimate(sky, ecefObserver, seaScale, pressureAnomalyPa, eqTideMean);
    out.barometricSurge = tide.barometricSurge;
    out.tideHeight = tide.tideHeight;
    out.springNeap = tide.springNeap;
    out.rainIntensity = std::clamp(rainMmH / 10.0, 0.0, 1.0);

    // 2. Wind velocity & JONSWAP fetch-limited sea state (Hasselmann et al. 1973; Kahma & Calkoen 1992)
    //    partitioned into distant-storm open-ocean swell + local wind-sea.
    out.windSpeed = speed;
    if (speed > 0.15) {
        out.windDirX = windX / speed;
        out.windDirZ = windZ / speed;
    } else {
        out.windDirX = 0.82;
        out.windDirZ = 0.57;
    }

    const double fetch = std::max(forcing.fetchMeters, 0.0);
    out.fetchMeters = fetch;
    const double u10 = std::min(speed, 36.0);
    double hsWind = 0.0;
    double tpWind = 4.2;
    if (u10 > 0.25) {
        // Pierson & Moskowitz (1964) fully-developed sea converted to U10 (U19.5/U10 = 1.07):
        // Hs = 0.2092 * 1.07^2 * U10^2/g = 0.240 * U10^2/g, Tp = 7.163 * 1.07 * U10/g = 7.66 * U10/g.
        const double xTilde = (Gravity * fetch) / (u10 * u10);
        const double hsPm = 0.24 * (u10 * u10) / Gravity;
        const double hsJonswap = 0.0016 * (u10 * u10 / Gravity) * std::sqrt(xTilde);
        hsWind = std::min(hsJonswap, hsPm);
        const double tpPm = 7.66 * (u10 / Gravity);
        const double tpJonswap = 0.286 * (u10 / Gravity) * core::exact::pow(xTilde, 0.33);
        tpWind = std::clamp(std::min(tpJonswap, tpPm), 2.2, 16.0);
    }

    const double hsSwell = std::clamp(forcing.swellHeight, 0.0, 4.8) * seaScale;
    const double hsWindScaled = hsWind * seaScale;

    // 3. Build six directional gravity-wave carriers:
    //    - Bands 0..1: long-period propagating distant-storm ocean swell (narrow directional spread).
    //    - Bands 2..5: local JONSWAP fetch-limited wind-sea (Mitsuyasu cos^(2s) directional spreading).
    //    Square-root weights preserve variance in each spectrum partition.
    //    Energy density is rho g Hs^2 / 16 (EPRI 2011).
    const double windAngle = core::exact::atan2(out.windDirZ, out.windDirX);
    const double swellLen = core::exact::hypot(forcing.swellDirX, forcing.swellDirZ);
    const double swellAngle = (swellLen > 0.1)
        ? core::exact::atan2(forcing.swellDirZ / swellLen, forcing.swellDirX / swellLen)
        : windAngle;
    const double localDepth = std::max(0.5, forcing.localBedDepth);

    // Wavelength scale from peak period Tp via deep-water L_p = g * Tp^2 / (2*pi).
    const double lpSwell = std::clamp((Gravity * forcing.swellPeriod * forcing.swellPeriod) / TwoPi, 36.0, 240.0);
    const double lpWind = std::clamp((Gravity * tpWind * tpWind) / TwoPi, 6.0, 140.0);
    constexpr std::array<double, 2> kSwellLenMul = {0.82, 0.36};
    constexpr std::array<double, 2> kSwellWeight = {0.62, 0.38};
    constexpr std::array<double, 2> kSwellSpread = {-0.26, 0.32};
    constexpr std::array<double, 4> kWindLenMul  = {0.72, 0.46, 0.28, 0.16};
    constexpr std::array<double, 4> kWindWeight  = {0.38, 0.28, 0.20, 0.14};
    constexpr std::array<double, 4> kWindSpread  = {-0.34, 0.44, -0.58, 0.22};

    double swellVariance = 0.0, windVariance = 0.0;
    for (std::size_t i = 0; i < WaveComponentCount; ++i) {
        const bool isSwell = i < SwellBands;
        const double ang = isSwell ? swellAngle + kSwellSpread[i] : windAngle + kWindSpread[i - SwellBands];
        const double dirX = core::exact::cos(ang), dirZ = core::exact::sin(ang);
        const double deepWavelength = isSwell
            ? std::clamp(lpSwell * kSwellLenMul[i], 28.0, 185.0)
            : std::clamp(lpWind * kWindLenMul[i - SwellBands], 3.8, 72.0);
        const double baseAmp = (isSwell ? hsSwell * std::sqrt(kSwellWeight[i])
            : hsWindScaled * std::sqrt(kWindWeight[i - SwellBands])) / WaveHeightPerAmplitude;

        const double k0 = TwoPi / deepWavelength;
        const double omega = std::sqrt(Gravity * k0);
        const double uAlong = forcing.currentX * dirX + forcing.currentZ * dirZ;
        const double propagatingK = propagatingWavenumber(k0, omega, localDepth, uAlong);
        // A blocked band carries no energy. Keep its clock running at the incoming frequency to
        // retain phase when a later forcing update lets it through again.
        const double k = propagatingK > 0.0 ? propagatingK : k0;
        const double wavelength = TwoPi / k;
        const double sigma = intrinsicFrequency(k, localDepth);
        const double cIntrinsic = sigma / k;
        const double ratio = std::clamp(uAlong / std::max(cIntrinsic, 1.0), -0.35, 0.45);
        const double currentAmpGain = 1.0 / std::sqrt(std::max(0.45, 1.0 + 1.6 * ratio));
        const double amp = propagatingK > 0.0 ? std::min(baseAmp * currentAmpGain, 0.125 * wavelength) : 0.0;
        out.components[i] = {
            .dirX = dirX,
            .dirZ = dirZ,
            .amplitude = amp,
            .wavelength = wavelength,
            .speed = omega / k,
            .phase = PhaseSeeds[i],
            .intrinsicOmega = sigma,
        };
        (isSwell ? swellVariance : windVariance) += amp * amp;
    }

    const double significantHeight = WaveHeightPerAmplitude * std::sqrt(swellVariance + windVariance);
    constexpr double maxHeight = 9.5;
    if (significantHeight > maxHeight) {
        for (auto& band : out.components) band.amplitude *= maxHeight / significantHeight;
    }
    out.significantHeight = std::min(significantHeight, maxHeight);
    out.dominantPeriod = (swellVariance >= windVariance && swellVariance > 0.0)
        ? std::clamp(forcing.swellPeriod, 6.0, 18.0) : tpWind;
    out.waveEnergy = SeaDensity * Gravity * out.significantHeight * out.significantHeight / 16.0;
    return out;
}

void rebaseWaveField(WaveField& next, const WaveField& previous,
                     double previousX, double previousZ, double nextX, double nextZ) {
    if (!previous.phasesInitialized) return;
    for (std::size_t i = 0; i < next.components.size(); ++i) {
        auto& band = next.components[i];
        const auto& old = previous.components[i];
        const double from = carrierPhase(old, previousX, previousZ, next.time);
        const double to = carrierPhase(band, nextX, nextZ, next.time);
        band.phase = std::remainder(old.phase + (from - to), TwoPi);
    }
}

} // namespace derivean::water
