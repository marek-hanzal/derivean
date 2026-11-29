// Cohesive S2 ocean/lake spectrum and surface evaluator (~550 lines): 2 distant-storm open-ocean swell
// trains + 4 fetch-limited JONSWAP (Hasselmann et al. 1973; Kahma & Calkoen 1992) wind-sea Gerstner trains
// with wave-current dispersion (Chawla & Kirby 2002), Moon+Sun equilibrium tide, inverse-barometer
// surge, radial impulses and vortices.
#include "water/fn/Waves.hpp"

#include "astronomy/fn/Tide.hpp"
#include "water/fn/WaterFlow.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {
namespace {

constexpr double TwoPi = 6.28318530717958647692;
constexpr double Gravity = 9.80665;        // m/s^2
constexpr double SeaDensity = 1025.0;      // kg/m^3
constexpr double LoveFactor = 0.69;        // 1 + k2 - h2 (IERS Conventions)
constexpr double ShelfAmplification = 2.2; // realistic open-coast tidal amplification (~+-1.1 m spring)
constexpr std::size_t SwellBands = 2;
constexpr double CrestMean = 0.46575960759364043; // exp(-1) I0(1)
constexpr double CrestScale = 1.45;
constexpr double WaveHeightPerAmplitude = 1.6281958654822106;
constexpr double EnvelopePeak = 1.50;
constexpr double CrestPeak = (1.0 - CrestMean) * CrestScale;

double intrinsicFrequency(double k, double depth) {
    return std::sqrt(Gravity * k * std::tanh(k * depth));
}

double intrinsicGroupSpeed(double k, double depth) {
    const double kd = k * depth;
    const double t = std::tanh(kd);
    return Gravity * (t + kd * (1.0 - t * t)) / (2.0 * std::sqrt(Gravity * k * t));
}

// Conserved absolute frequency ω = k U + sqrt(g k tanh(k d)). Only the smaller root on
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

struct WaveCoordinates {
    double carrier;
    double groupX;
    double groupZ;
};

WaveCoordinates waveCoordinates(const WaveComponent& wave, double x, double z, double time) {
    const double k = TwoPi / wave.wavelength;
    const double along = k * (wave.dirX * x + wave.dirZ * z);
    const double across = k * (-wave.dirZ * x + wave.dirX * z);
    const double elapsedPhase = k * wave.speed * time;
    return {
        along - elapsedPhase,
        along * 0.16 - elapsedPhase * 0.08,
        across * 0.34,
    };
}

double waveFract(double x) {
    return x - std::floor(x);
}

// Identical value-noise hash to GPU waveSurface.ts & CPU WaveField.ts so C++ buoyancy,
// 3D displaced crests, and underwater camera waterline agree across ocean swells.
double waveHash(double px, double pz) {
    const double qx = waveFract(px * 127.1);
    const double qz = waveFract(pz * 311.7);
    const double d = qx * (qx + 34.5) + qz * (qz + 34.5);
    return waveFract((qx + d) * (qz + d));
}

double waveNoise(double px, double pz) {
    const double ix = std::floor(px);
    const double iz = std::floor(pz);
    const double fx = px - ix;
    const double fz = pz - iz;
    const double ux = fx * fx * (3.0 - 2.0 * fx);
    const double uz = fz * fz * (3.0 - 2.0 * fz);
    const double a = waveHash(ix, iz);
    const double b = waveHash(ix + 1.0, iz);
    const double c = waveHash(ix, iz + 1.0);
    const double d = waveHash(ix + 1.0, iz + 1.0);
    const double lo = a + (b - a) * ux;
    const double hi = c + (d - c) * ux;
    return lo + (hi - lo) * uz;
}

struct BandSample {
    double k;
    double theta;
    double amplitude;
};

BandSample sampleBand(const WaveComponent& wave, std::size_t band, double x, double z,
                      double time, double amplitudeScale) {
    const WaveCoordinates at = waveCoordinates(wave, x, z, time);
    const double cellX = at.groupX + wave.groupOffsetX + double(band) * 3.7;
    const double cellZ = at.groupZ + wave.groupOffsetZ + double(band) * 5.3;
    const double bend = (waveNoise(cellX * 1.15, cellZ * 1.15) - 0.5) * 3.4
                      + (waveNoise(cellX * 0.52 + 9.1, cellZ * 0.52 + 4.3) - 0.5) * 2.2;
    const double envelope = 0.28 + 1.22 * waveNoise(cellX, cellZ);
    return {
        TwoPi / wave.wavelength,
        std::remainder(at.carrier + wave.phase, TwoPi) + bend,
        wave.amplitude * amplitudeScale * envelope,
    };
}

// Six directional Gerstner band phase seeds & base steepness values (2 swell + 4 JONSWAP wind-sea).
struct BandSpec {
    double phaseSeed;
    double steepness;
};

constexpr std::array<BandSpec, WaveComponentCount> Bands{{
    {0.41, 0.62},
    {1.93, 0.66},
    {3.17, 0.70},
    {4.62, 0.74},
    {0.88, 0.76},
    {2.54, 0.78},
}};

} // namespace

TideEstimate computeTideEstimate(
    const Sky& sky,
    Vec3 ecefObserver,
    double seaScale,
    double pressurePa,
    double eqTideMean) {
    TideEstimate est{};
    constexpr double StandardPressurePa = 101325.0;
    const double eqTide = equilibriumTide(sky, ecefObserver) - eqTideMean;
    const double astroTide = std::clamp(eqTide * LoveFactor * ShelfAmplification * seaScale, -2.2, 2.2);
    est.barometricSurge = std::clamp(((StandardPressurePa - pressurePa) / (SeaDensity * Gravity)) * seaScale, -0.6, 1.4);
    est.tideHeight = astroTide + est.barometricSurge;
    const double sunLen = length(sky.sun);
    const double moonLen = length(sky.moon);
    if (sunLen > 1.0 && moonLen > 1.0) {
        const double align = dot(sky.sun, sky.moon) / (sunLen * moonLen);
        est.springNeap = std::clamp(align * align, 0.0, 1.0);
    }
    return est;
}

WaveField computeWaveField(
    const Sky& sky,
    Vec3 ecefObserver,
    double seaLevel,
    double windX,
    double windZ,
    double waveTime,
    double seaScale,
    double pressurePa,
    double rainMmH,
    const WaterChemistry& chemistry,
    double eqTideMean,
    const WaveForcing& forcing) {
    WaveField out;
    out.seaLevel = seaLevel;
    out.time = waveTime;
    out.phasesInitialized = true;

    // 0. Physical water optics from local chemistry, temperature, salinity, sediment, and planetary epoch
    //    (Pope & Fry 1997 pure-water baseline + phytoplankton chlorophyll + CDOM + suspended fines + Fe2+/silica).
    const double coldFrac = std::clamp((22.0 - chemistry.temperatureC) / 22.0, 0.0, 1.0);
    const double chlorophyll = 0.06 + 0.78 * coldFrac * coldFrac;
    const double brackish = std::clamp((20.0 - chemistry.salinity) / 20.0, 0.0, 1.0);
    const double shelfStir = std::clamp((12.0 - chemistry.waterDepth) / 12.0, 0.0, 1.0)
                           * std::clamp(std::hypot(windX, windZ) / 16.0, 0.0, 1.0);
    const double turbidity = std::clamp(chemistry.sedimentTurbidity * (0.45 + 0.55 * shelfStir) + brackish * 0.25, 0.0, 1.0);
    const double archeanFe = std::clamp((2.3 - chemistry.planetAgeGyr) / 1.0, 0.0, 1.0);
    const double mineral = std::clamp(chemistry.mineralIron + archeanFe * 0.65, 0.0, 1.0);
    const double carb = std::clamp(chemistry.carbonate, 0.0, 1.0);

    // Beer-Lambert spectral absorption (1/m): clear warm seas see 25..45 m; cold/turbid/anoxic seas shift naturally.
    out.absorption = {
        0.35 + 0.04 * chlorophyll + 0.14 * turbidity + 0.08 * mineral,
        0.048 + 0.022 * chlorophyll + 0.11 * turbidity + 0.015 * mineral,
        0.016 + 0.036 * chlorophyll + 0.16 * turbidity + 0.065 * mineral + 0.025 * brackish,
    };
    // Dark volume back-scatter albedo (never milky cream!): jewel sapphire in tropics, emerald in cold/Fe seas.
    out.scatter = {
        0.0014 + 0.0010 * chlorophyll + 0.016 * turbidity + 0.004 * mineral + 0.002 * carb,
        0.0125 + 0.0095 * chlorophyll + 0.015 * turbidity + 0.018 * mineral + 0.014 * carb,
        0.0320 - 0.0100 * chlorophyll - 0.012 * turbidity + 0.006 * mineral + 0.010 * carb,
    };

    // 1. Volume-conserving astronomical tide (wet-mask mean removed; DREV-041) + inverse barometer storm surge.
    const TideEstimate tide = computeTideEstimate(sky, ecefObserver, seaScale, pressurePa, eqTideMean);
    out.barometricSurge = tide.barometricSurge;
    out.tideHeight = tide.tideHeight;
    out.springNeap = tide.springNeap;
    out.rainIntensity = std::clamp(rainMmH / 10.0, 0.0, 1.0);

    // 2. Wind velocity & JONSWAP fetch-limited sea state (Hasselmann et al. 1973; Kahma & Calkoen 1992)
    //    partitioned into distant-storm open-ocean swell + local wind-sea.
    const double speed = std::hypot(windX, windZ);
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
        // Dimensionless fetch X~ = g * F / U10^2; JONSWAP growth capped at Pierson-Moskowitz fully-developed sea.
        const double xTilde = (Gravity * fetch) / (u10 * u10);
        const double hsPm = 0.24 * (u10 * u10) / Gravity;
        const double hsJonswap = 0.0016 * (u10 * u10 / Gravity) * std::sqrt(xTilde);
        hsWind = std::min(hsJonswap, hsPm);
        const double tpPm = 8.13 * (u10 / Gravity);
        const double tpJonswap = 0.286 * (u10 / Gravity) * std::pow(xTilde, 0.33);
        tpWind = std::clamp(std::min(tpJonswap, tpPm), 2.2, 16.0);
    }

    const double hsSwell = std::clamp(forcing.swellHeight, 0.0, 4.8) * seaScale;
    const double hsWindScaled = hsWind * seaScale;

    // 3. Build 6 directional Gerstner trains:
    //    - Bands 0..1: long-period propagating distant-storm ocean swell (narrow directional spread).
    //    - Bands 2..5: local JONSWAP fetch-limited wind-sea (Mitsuyasu cos^(2s) directional spreading).
    //    Square-root weights preserve variance in each spectrum partition. WaveHeightPerAmplitude
    //    is 4 times the RMS of the zero-mean crest profile and the procedural group envelope
    //    under uniform phase and value-noise corners. Energy density is ρ g Hs² / 16 (EPRI 2011).
    const double windAngle = std::atan2(out.windDirZ, out.windDirX);
    const double swellLen = std::hypot(forcing.swellDirX, forcing.swellDirZ);
    const double swellAngle = (swellLen > 0.1)
        ? std::atan2(forcing.swellDirZ / swellLen, forcing.swellDirX / swellLen)
        : windAngle;
    const double localDepth = std::max(0.5, forcing.localBedDepth);
    const double chopScale = std::clamp(0.76 + speed / 15.0, 0.76, 1.32);

    // Wavelength scale from peak period Tp via deep-water L_p = g * Tp^2 / (2*pi).
    const double lpSwell = std::clamp((Gravity * forcing.swellPeriod * forcing.swellPeriod) / TwoPi, 32.0, 220.0);
    const double lpWind = std::clamp((Gravity * tpWind * tpWind) / TwoPi, 6.0, 140.0);
    constexpr std::array<double, 2> kSwellLenMul = {0.62, 0.40};
    constexpr std::array<double, 2> kSwellWeight = {0.62, 0.38};
    constexpr std::array<double, 2> kSwellSpread = {-0.14, 0.19};
    constexpr std::array<double, 4> kWindLenMul  = {0.72, 0.46, 0.28, 0.16};
    constexpr std::array<double, 4> kWindWeight  = {0.38, 0.28, 0.20, 0.14};
    constexpr std::array<double, 4> kWindSpread  = {-0.34, 0.44, -0.58, 0.22};

    double swellVariance = 0.0, windVariance = 0.0;
    for (std::size_t i = 0; i < WaveComponentCount; ++i) {
        const bool isSwell = i < SwellBands;
        const double ang = isSwell ? swellAngle + kSwellSpread[i] : windAngle + kWindSpread[i - SwellBands];
        const double dirX = std::cos(ang), dirZ = std::sin(ang);
        const double deepWavelength = isSwell
            ? std::clamp(lpSwell * kSwellLenMul[i], 22.0, 140.0)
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
        const double q = std::clamp(Bands[i].steepness * chopScale * currentAmpGain, 0.35, 0.88);
        out.components[i] = {
            .dirX = dirX,
            .dirZ = dirZ,
            .amplitude = amp,
            .wavelength = wavelength,
            .speed = omega / k,
            .steepness = q,
            .phase = Bands[i].phaseSeed,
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
        const WaveCoordinates from = waveCoordinates(old, previousX, previousZ, next.time);
        const WaveCoordinates to = waveCoordinates(band, nextX, nextZ, next.time);
        band.phase = std::remainder(old.phase + (from.carrier - to.carrier), TwoPi);
        band.groupOffsetX = old.groupOffsetX + (from.groupX - to.groupX);
        band.groupOffsetZ = old.groupOffsetZ + (from.groupZ - to.groupZ);
    }
}

WaveImpulse makeWaveImpulse(Vec3 origin, double startTime, double energyJoules, WaveImpulseKind kind) {
    const double e = std::max(100.0, energyJoules);
    const double logE = std::log10(e);
    WaveImpulse imp;
    imp.origin = origin;
    imp.startTime = startTime;
    imp.kind = kind;

    switch (kind) {
        case WaveImpulseKind::Splash:
            imp.amplitude = std::clamp(0.08 + 0.14 * std::max(0.0, logE - 2.5), 0.08, 0.85);
            imp.wavelength = std::clamp(3.2 + 1.1 * std::max(0.0, logE - 2.5), 3.2, 9.5);
            imp.speed = std::sqrt(Gravity * imp.wavelength / TwoPi);
            imp.damping = 0.035;
            break;
        case WaveImpulseKind::Landslide:
            imp.amplitude = std::clamp(0.45 + 0.35 * std::max(0.0, logE - 6.0), 0.45, 3.2);
            imp.wavelength = std::clamp(16.0 + 5.5 * std::max(0.0, logE - 6.0), 16.0, 48.0);
            imp.speed = std::clamp(std::sqrt(Gravity * imp.wavelength / TwoPi) * 1.4, 7.0, 18.0);
            imp.damping = 0.008;
            break;
        case WaveImpulseKind::Earthquake:
            imp.amplitude = std::clamp(1.2 + 0.65 * std::max(0.0, logE - 10.0), 1.2, 7.5);
            imp.wavelength = std::clamp(55.0 + 25.0 * std::max(0.0, logE - 10.0), 55.0, 220.0);
            imp.speed = std::clamp(18.0 + 7.5 * std::max(0.0, logE - 10.0), 18.0, 62.0);
            imp.damping = 0.0018;
            break;
        case WaveImpulseKind::Volcano:
            imp.amplitude = std::clamp(1.8 + 0.85 * std::max(0.0, logE - 11.0), 1.8, 10.0);
            imp.wavelength = std::clamp(70.0 + 30.0 * std::max(0.0, logE - 11.0), 70.0, 260.0);
            imp.speed = std::clamp(24.0 + 8.5 * std::max(0.0, logE - 11.0), 24.0, 72.0);
            imp.damping = 0.0014;
            break;
    }
    return imp;
}

void pruneWaveImpulses(std::vector<WaveImpulse>& impulses, double waveTime) {
    std::erase_if(impulses, [waveTime](const WaveImpulse& imp) {
        const double age = waveTime - imp.startTime;
        if (age < 0.0) return false;
        const double r = imp.speed * age;
        const double refRadius = std::max(3.0, imp.wavelength * 0.5);
        const double peak = imp.amplitude * std::exp(-imp.damping * r) / std::sqrt(1.0 + r / refRadius);
        return peak < 0.004 || age > 180.0;
    });
}

WaveSample sampleWaveField(
    const WaveField& field,
    double x,
    double z,
    double bedDepth,
    bool isOcean,
    double lakeFetch,
    const WaterFlowGrid* localFlow) {
    WaveSample s{};
    WaterVortexSample vortex{};
    if (localFlow) {
        vortex = sampleWaterVortices(*localFlow, x, z, isOcean ? WaterMedium::Marine : WaterMedium::Fresh);
    } else if (!field.vortices.empty()) {
        Vec2 slope{};
        evalVorticesAt(field.vortices, x, z, vortex.funnelDrop, vortex.velX, vortex.velZ, vortex.downPull, &slope, 0);
        vortex.slopeX = slope.x;
        vortex.slopeZ = slope.z;
    }

    const double drop = std::clamp(vortex.funnelDrop, 0.0, std::max(0.0, bedDepth));
    const double depth = std::max(0.0, bedDepth - drop);
    const double fetch = isOcean ? 1.0 : std::clamp(lakeFetch, 0.15, 0.75);
    const std::size_t firstBand = isOcean ? 0 : SwellBands;
    const double s1 = std::clamp((depth + 0.75) / 6.25, 0.0, 1.0);
    const double s2 = std::clamp((depth + 0.85) / 1.20, 0.0, 1.0);
    const double depthDamp = (s1 * s1 * (3.0 - 2.0 * s1)) * 0.88 + (s2 * s2 * (3.0 - 2.0 * s2)) * 0.12;

    double oscillation = 0.0;
    double dhdx = 0.0, dhdz = 0.0;
    double vx = 0.0, vz = 0.0;
    double crestEnergy = 0.0;
    double envelopeBound = 0.0;

    // Radial packets are local to the disturbance. Both seas and lakes retain them.
    const double impShoal = 1.0 + 0.45 * std::exp(-depth * 0.35);
    for (const auto& imp : field.impulses) {
        const double age = field.time - imp.startTime;
        if (age < 0.0) continue;
        const double dx = x - imp.origin.x;
        const double dz = z - imp.origin.z;
        const double r = std::hypot(dx, dz);
        const double front = imp.speed * age;
        const double sigma = std::max(imp.wavelength * 0.85, 3.0 + 0.14 * front);
        const double delta = r - front;
        if (std::abs(delta) > 3.5 * sigma) continue;

        const double refRadius = std::max(3.0, imp.wavelength * 0.5);
        const double env = imp.amplitude * impShoal * std::exp(-imp.damping * r)
                         / std::sqrt(1.0 + r / refRadius)
                         * std::exp(-(delta * delta) / (2.0 * sigma * sigma));
        envelopeBound += std::abs(env);
        const double k = TwoPi / std::max(1.0, imp.wavelength);
        const double arg = k * delta;
        const double eta = env * std::cos(arg);
        oscillation += eta;

        if (r > 1e-3) {
            const double dEtaDr = eta * (-delta / (sigma * sigma) - imp.damping - 0.5 / (refRadius + r))
                                - env * k * std::sin(arg);
            const double ux = dx / r;
            const double uz = dz / r;
            dhdx += dEtaDr * ux;
            dhdz += dEtaDr * uz;
            const double impVel = imp.speed * std::clamp(eta / std::max(0.6, depth), -1.5, 1.5);
            vx += ux * impVel;
            vz += uz * impVel;
        }
        crestEnergy += std::max(0.0, eta) * k * 1.4;
    }

    // One depth budget for the whole wave field, covering crests and troughs regardless of
    // phase alignment. Battjes & Janssen's H/d≈0.88 gives the half-height cap 0.44*d.
    const double baseScale = fetch * depthDamp;
    for (std::size_t i = firstBand; i < field.components.size(); ++i) {
        const auto& band = field.components[i];
        if (band.amplitude <= 1e-5 || band.wavelength <= 1e-3) continue;
        envelopeBound += band.amplitude * baseScale * EnvelopePeak * CrestPeak;
    }
    const double depthScale = envelopeBound > 0.0 ? std::min(1.0, 0.44 * depth / envelopeBound) : 1.0;
    oscillation *= depthScale;
    dhdx *= depthScale;
    dhdz *= depthScale;
    vx *= depthScale;
    vz *= depthScale;
    crestEnergy *= depthScale;

    // Invert the horizontal Gerstner displacement with the same amplitude used for the height.
    const double bandScale = baseScale * depthScale;
    double invX = 0.0, invZ = 0.0;
    for (std::size_t i = firstBand; i < field.components.size(); ++i) {
        const auto& band = field.components[i];
        if (band.amplitude <= 1e-5 || band.wavelength <= 1e-3) continue;
        const BandSample at = sampleBand(band, i, x, z, field.time, bandScale);
        const double q = band.steepness / std::max(1.0, at.k * at.amplitude * 6.0);
        const double shift = q * at.amplitude * std::cos(at.theta);
        invX += band.dirX * shift;
        invZ += band.dirZ * shift;
    }
    const double p0x = x - invX;
    const double p0z = z - invZ;

    double dispX = 0.0, dispZ = 0.0;
    for (std::size_t i = firstBand; i < field.components.size(); ++i) {
        const auto& band = field.components[i];
        if (band.amplitude <= 1e-5 || band.wavelength <= 1e-3) continue;
        const BandSample at = sampleBand(band, i, p0x, p0z, field.time, bandScale);
        const double cosT = std::cos(at.theta);
        const double w = std::exp(std::sin(at.theta) - 1.0);
        const double peaked = (w - CrestMean) * CrestScale;

        oscillation += at.amplitude * peaked;
        const double q = band.steepness / std::max(1.0, at.k * at.amplitude * 6.0);
        dispX += q * at.amplitude * band.dirX * cosT;
        dispZ += q * at.amplitude * band.dirZ * cosT;

        const double slope = at.k * at.amplitude * cosT * w * CrestScale;
        dhdx += band.dirX * slope;
        dhdz += band.dirZ * slope;

        const double sigma = band.intrinsicOmega > 0.0 ? band.intrinsicOmega : band.speed * at.k;
        const double orbital = sigma * at.amplitude * peaked;
        vx += band.dirX * orbital;
        vz += band.dirZ * orbital;
        crestEnergy += std::max(0.0, peaked) * at.k * at.amplitude;
    }

    const double tide = isOcean ? field.tideHeight : 0.0;
    const double h = tide - drop + oscillation;
    if (drop == vortex.funnelDrop) {
        dhdx += vortex.slopeX;
        dhdz += vortex.slopeZ;
    }
    vx += vortex.velX;
    vz += vortex.velZ;

    const double invN = 1.0 / std::sqrt(1.0 + dhdx * dhdx + dhdz * dhdz);
    s.height = h;
    s.dispX = dispX;
    s.dispZ = dispZ;
    s.normalX = -dhdx * invN;
    s.normalY = invN;
    s.normalZ = -dhdz * invN;
    s.vx = vx;
    s.vz = vz;
    s.steepness = std::hypot(dhdx, dhdz);

    // Breaking intensity combines:
    // 1) Shoreline depth-limited surf breaking (McCowan H/d -> 0.78 as water shallows onto beach)
    // 2) Open-water wind whitecaps when wave steepness + wind energy exceeds critical slope.
    const double shoreBreak = std::clamp((1.45 - depth) / 1.35, 0.0, 1.0)
                            * std::clamp((crestEnergy * 3.2 + std::max(0.0, oscillation) * 1.4), 0.0, 1.0);
    const double windWhitecap = std::clamp((crestEnergy - 0.16) * 4.5, 0.0, 1.0)
                              * std::clamp((field.windSpeed - 3.5) / 10.0, 0.0, 1.0);
    s.breaking = std::clamp(std::max(shoreBreak, windWhitecap), 0.0, 1.0);
    return s;
}

} // namespace derivean::sim
