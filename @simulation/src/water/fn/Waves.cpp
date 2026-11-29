// Cohesive S2 ocean & lake wave spectrum solver (~320 lines): computes 6 wind-driven Gerstner wave trains
// (Pierson-Moskowitz / WMO Sea State 3-7), astronomical Moon+Sun equilibrium tide, inverse-barometer storm
// surge, liquid rain intensity, and radial seismic/volcanic/splash wave impulses from one authoritative contract.
#include "water/fn/Waves.hpp"

#include "astronomy/fn/Tide.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {
namespace {

constexpr double TwoPi = 6.28318530717958647692;
constexpr double Gravity = 9.80665;        // m/s^2
constexpr double SeaDensity = 1025.0;      // kg/m^3
constexpr double LoveFactor = 0.69;        // 1 + k2 - h2 (IERS Conventions)
constexpr double ShelfAmplification = 2.2; // realistic open-coast tidal amplification (~+-1.1 m spring)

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

// Six octave-spaced directional wave bands (wavelength ratio, amplitude share, angle offset rad, phase seed).
struct BandSpec {
    double wavelength;
    double ampWeight;
    double angleOffset;
    double phaseSeed;
    double steepness;
};

constexpr std::array<BandSpec, WaveComponentCount> Bands{{
    {52.0, 0.34, -0.22, 0.41, 0.62},
    {33.0, 0.25,  0.31, 1.93, 0.66},
    {20.5, 0.17, -0.39, 3.17, 0.70},
    {13.0, 0.12,  0.52, 4.62, 0.74},
    { 8.0, 0.07, -0.61, 0.88, 0.76},
    { 4.6, 0.05,  0.17, 2.54, 0.78},
}};

} // namespace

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
    double eqTideMean) {
    WaveField out;
    out.seaLevel = seaLevel;
    out.time = waveTime;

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
    constexpr double StandardPressurePa = 101325.0;
    const double eqTide = equilibriumTide(sky, ecefObserver) - eqTideMean;
    const double astroTide = std::clamp(eqTide * LoveFactor * ShelfAmplification * seaScale, -2.2, 2.2);
    out.barometricSurge = std::clamp(((StandardPressurePa - pressurePa) / (SeaDensity * Gravity)) * seaScale, -0.6, 1.4);
    out.tideHeight = astroTide + out.barometricSurge;
    out.rainIntensity = std::clamp(rainMmH / 10.0, 0.0, 1.0);

    const double sunLen = length(sky.sun);
    const double moonLen = length(sky.moon);
    if (sunLen > 1.0 && moonLen > 1.0) {
        const double align = dot(sky.sun, sky.moon) / (sunLen * moonLen);
        out.springNeap = std::clamp(align * align, 0.0, 1.0);
    }

    // 2. Wind velocity & Beaufort / Pierson-Moskowitz sea state energy.
    const double speed = std::hypot(windX, windZ);
    out.windSpeed = speed;
    if (speed > 0.15) {
        out.windDirX = windX / speed;
        out.windDirZ = windZ / speed;
    } else {
        // Gentle prevailing swell direction when local wind is calm.
        out.windDirX = 0.82;
        out.windDirZ = 0.57;
    }

    // Significant wave height Hs (WMO Sea State 3..7):
    // Real open oceans always carry long-traveling distant-storm swell (Hs ~ 1.35 m even in a gentle local
    // breeze), building powerfully with local wind to 3..4.5 m rolling swells at 12 m/s and 6.5..8.0 m storm
    // seas in gales, with +20% coastal energy boost during New/Full Moon spring-tide syzygy.
    const double windTerm = 0.085 * std::pow(std::min(speed, 32.0), 1.38);
    const double lunarBoost = 1.0 + 0.20 * out.springNeap;
    const double hs = std::clamp((1.35 + windTerm) * lunarBoost * seaScale, 0.0, 8.2);
    out.significantHeight = hs;
    out.waveEnergy = 0.125 * SeaDensity * Gravity * hs * hs;

    // 3. Build 6 coherent Gerstner wave trains aligned around the wind direction.
    const double baseAngle = std::atan2(out.windDirZ, out.windDirX);
    const double windStretch = 0.88 + 0.38 * std::clamp(speed / 16.0, 0.0, 1.5);
    // Peak-to-trough wave envelope calibrated so real 1.5..6 m rolling ocean swells visibly heave in 3D.
    const double ampBudget = hs * 0.72;
    const double chopScale = std::clamp(0.78 + speed / 15.0 + 0.18 * out.springNeap, 0.78, 1.32);

    for (std::size_t i = 0; i < WaveComponentCount; ++i) {
        const auto& b = Bands[i];
        const double ang = baseAngle + b.angleOffset;
        const double wavelength = b.wavelength * windStretch;
        const double k = TwoPi / wavelength;
        const double speedPhase = std::sqrt(Gravity / k);
        // Cap individual steepness so sum(k * A * Q) remains safely below breaking self-intersection.
        const double amp = std::min(ampBudget * b.ampWeight, 0.125 * wavelength);
        const double q = std::clamp(b.steepness * chopScale, 0.38, 0.88);
        out.components[i] = {
            std::cos(ang),
            std::sin(ang),
            amp,
            wavelength,
            speedPhase,
            q,
            b.phaseSeed,
        };
    }
    return out;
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
    double lakeFetch) {
    WaveSample s{};
    const double fetch = isOcean ? 1.0 : std::clamp(lakeFetch, 0.15, 0.75);
    const double d = std::max(0.02, bedDepth);
    // Depth-limited breaking amplitude cap (Battjes & Janssen 1978, gamma ~ 0.88 -> maxAmp = 0.44 * d)
    // shared identically by C++ sampleWaveField, TS WaveField.surfaceHeightAt, and GPU waveSurface.ts (DREV-019).
    const double s1 = std::clamp((bedDepth + 0.75) / 6.25, 0.0, 1.0);
    const double s2 = std::clamp((bedDepth + 0.85) / 1.20, 0.0, 1.0);
    const double depthDamp = (s1 * s1 * (3.0 - 2.0 * s1)) * 0.88 + (s2 * s2 * (3.0 - 2.0 * s2)) * 0.12;
    const double maxAmp = 0.44 * std::max(0.20, d);

    // 1-step inverse Gerstner XZ correction matching GPU `evalOceanSurfaceY` and CPU `WaveField.surfaceHeightAt`.
    double invX = 0.0, invZ = 0.0;
    for (size_t i = 0; i < field.components.size(); ++i) {
        const auto& c = field.components[i];
        if (c.amplitude <= 1e-5 || c.wavelength <= 1e-3) continue;
        const double k = TwoPi / c.wavelength;
        const double perpX = -c.dirZ, perpZ = c.dirX;
        const double along = c.dirX * x + c.dirZ * z;
        const double across = perpX * x + perpZ * z;
        const double cellX = along * k * 0.16 - field.time * c.speed * k * 0.08 + double(i) * 3.7;
        const double cellY = across * k * 0.34 + double(i) * 5.3;
        const double localBend = (waveNoise(cellX * 1.15, cellY * 1.15) - 0.5) * 3.4
                               + (waveNoise(cellX * 0.52 + 9.1, cellY * 0.52 + 4.3) - 0.5) * 2.2;
        const double groupEnv = 0.28 + 1.22 * waveNoise(cellX, cellY);
        const double a = std::min(c.amplitude * fetch * depthDamp * groupEnv, maxAmp);
        const double q = c.steepness / std::max(1.0, k * a * 6.0);
        const double theta = k * (along - c.speed * field.time) + c.phase + localBend;
        const double shift = q * a * std::cos(theta);
        invX += c.dirX * shift;
        invZ += c.dirZ * shift;
    }
    const double p0x = x - invX;
    const double p0z = z - invZ;

    double h = isOcean ? field.tideHeight : 0.0;
    double dispX = 0.0, dispZ = 0.0;
    double dhdx = 0.0, dhdz = 0.0;
    double vx = 0.0, vz = 0.0;
    double crestEnergy = 0.0;

    for (size_t i = 0; i < field.components.size(); ++i) {
        const auto& c = field.components[i];
        if (c.amplitude <= 1e-5 || c.wavelength <= 1e-3) continue;
        const double k = TwoPi / c.wavelength;
        const double perpX = -c.dirZ;
        const double perpZ = c.dirX;
        const double along = c.dirX * p0x + c.dirZ * p0z;
        const double across = perpX * p0x + perpZ * p0z;
        const double cellX = along * k * 0.16 - field.time * c.speed * k * 0.08 + double(i) * 3.7;
        const double cellY = across * k * 0.34 + double(i) * 5.3;
        const double localBend = (waveNoise(cellX * 1.15, cellY * 1.15) - 0.5) * 3.4
                               + (waveNoise(cellX * 0.52 + 9.1, cellY * 0.52 + 4.3) - 0.5) * 2.2;
        const double groupEnv = 0.28 + 1.22 * waveNoise(cellX, cellY);
        const double amp = c.amplitude * fetch * depthDamp * groupEnv;
        const double a = std::min(amp, maxAmp);
        const double theta = k * (along - c.speed * field.time) + c.phase + localBend;
        const double sinT = std::sin(theta);
        const double cosT = std::cos(theta);
        const double w = std::exp(sinT - 1.0);
        const double peaked = (w - 0.48) * 1.45;

        h += a * peaked;
        const double q = c.steepness / std::max(1.0, k * a * 6.0);
        dispX += q * a * c.dirX * cosT;
        dispZ += q * a * c.dirZ * cosT;

        const double slope = k * a * cosT * w * 1.45;
        dhdx += c.dirX * slope;
        dhdz += c.dirZ * slope;

        // Orbital horizontal velocity at the surface: positive shoreward on crests, seaward in troughs.
        const double orb = c.speed * k * a * peaked;
        vx += c.dirX * orb;
        vz += c.dirZ * orb;

        // Positive crest contribution weighted by wave steepness for whitecap detection.
        crestEnergy += std::max(0.0, peaked) * k * a;
    }

    // Radial dispersive impulse packets (splashes, landslides, earthquakes, volcanoes) — affect BOTH seas and lakes!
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
        // Shoaling amplifies tsunamis as they enter shallow coastal shelves (Green's law)!
        const double impShoal = 1.0 + 0.45 * std::exp(-d * 0.35);
        const double env = imp.amplitude * impShoal * std::exp(-imp.damping * r)
                         / std::sqrt(1.0 + r / refRadius)
                         * std::exp(-(delta * delta) / (2.0 * sigma * sigma));
        const double k = TwoPi / std::max(1.0, imp.wavelength);
        const double arg = k * delta;
        const double cosA = std::cos(arg);
        const double sinA = std::sin(arg);
        const double eta = env * cosA;
        h += eta;

        const double dEnvDr = env * (-delta / (sigma * sigma));
        const double dEtaDr = dEnvDr * cosA - env * k * sinA;
        if (r > 1e-3) {
            const double ux = dx / r;
            const double uz = dz / r;
            dhdx += dEtaDr * ux;
            dhdz += dEtaDr * uz;
            const double impVel = imp.speed * std::clamp(eta / std::max(0.6, d), -1.5, 1.5);
            vx += ux * impVel;
            vz += uz * impVel;
        }
        crestEnergy += std::max(0.0, eta) * k * 1.4;
    }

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
    const double shoreBreak = std::clamp((1.45 - d) / 1.35, 0.0, 1.0)
                            * std::clamp((crestEnergy * 3.2 + std::max(0.0, h - (isOcean ? field.tideHeight : 0.0)) * 1.4), 0.0, 1.0);
    const double windWhitecap = std::clamp((crestEnergy - 0.16) * 4.5, 0.0, 1.0)
                              * std::clamp((field.windSpeed - 3.5) / 10.0, 0.0, 1.0);
    s.breaking = std::clamp(std::max(shoreBreak, windWhitecap), 0.0, 1.0);
    return s;
}

} // namespace derivean::sim
