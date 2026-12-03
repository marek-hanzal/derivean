#include "water/fn/WavesInternal.hpp"

#include "core/fn/Exact.hpp"
#include "water/fn/WaterFlow.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::water {

WaveImpulse makeWaveImpulse(geometry::Vec3 origin, double startTime, double energyJoules, WaveImpulseKind kind) {
    const double e = std::max(100.0, energyJoules);
    const double logE = core::exact::log10(e);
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
        case WaveImpulseKind::Impact:
            imp.amplitude = std::clamp(2.4 + 1.10 * std::max(0.0, logE - 12.0), 2.4, 14.0);
            imp.wavelength = std::clamp(85.0 + 35.0 * std::max(0.0, logE - 12.0), 85.0, 320.0);
            imp.speed = std::clamp(28.0 + 9.5 * std::max(0.0, logE - 12.0), 28.0, 80.0);
            imp.damping = 0.0012;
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
        const double peak = imp.amplitude * core::exact::exp(-imp.damping * r) / std::sqrt(1.0 + r / refRadius);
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
        core::Vec2 slope{};
        evalVorticesAt(field.vortices, x, z, vortex.funnelDrop, vortex.velX, vortex.velZ, vortex.downPull, &slope, 0);
        vortex.slopeX = slope.x;
        vortex.slopeZ = slope.z;
    }

    const double drop = std::clamp(vortex.funnelDrop, 0.0, std::max(0.0, bedDepth));
    const double depth = std::max(0.0, bedDepth - drop);
    const double fetch = isOcean ? 1.0 : std::clamp(lakeFetch, 0.0, 0.75);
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
    const double impShoal = 1.0 + 0.45 * core::exact::exp(-depth * 0.35);
    for (const auto& imp : field.impulses) {
        const double age = field.time - imp.startTime;
        if (age < 0.0) continue;
        const double dx = x - imp.origin.x;
        const double dz = z - imp.origin.z;
        const double r = core::exact::hypot(dx, dz);
        const double front = imp.speed * age;
        const double sigma = std::max(imp.wavelength * 0.85, 3.0 + 0.14 * front);
        const double delta = r - front;
        if (std::abs(delta) > 3.5 * sigma) continue;

        const double refRadius = std::max(3.0, imp.wavelength * 0.5);
        const double env = imp.amplitude * impShoal * core::exact::exp(-imp.damping * r)
                         / std::sqrt(1.0 + r / refRadius)
                         * core::exact::exp(-(delta * delta) / (2.0 * sigma * sigma));
        envelopeBound += std::abs(env);
        const double k = TwoPi / std::max(1.0, imp.wavelength);
        const double arg = k * delta;
        const double eta = env * core::exact::cos(arg);
        oscillation += eta;

        if (r > 1e-3) {
            const double dEtaDr = eta * (-delta / (sigma * sigma) - imp.damping - 0.5 / (refRadius + r))
                                - env * k * core::exact::sin(arg);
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
    // phase alignment. Battjes & Janssen's H/d~=0.88 gives the half-height cap 0.44*d.
    const double baseScale = fetch * depthDamp;
    for (std::size_t i = firstBand; i < field.components.size(); ++i) {
        const auto& band = field.components[i];
        if (band.amplitude <= 1e-5 || band.wavelength <= 1e-3) continue;
        envelopeBound += band.amplitude * baseScale;
    }
    const double depthScale = envelopeBound > 0.0 ? std::min(1.0, 0.44 * depth / envelopeBound) : 1.0;
    oscillation *= depthScale;
    dhdx *= depthScale;
    dhdz *= depthScale;
    vx *= depthScale;
    vz *= depthScale;
    crestEnergy *= depthScale;

    // Linear gravity-wave height field. The renderer evaluates this same carrier and
    // differentiates the phase at locally constant depth (Airy 1845, docs/credits/coasts.md).
    const double bandScale = baseScale * depthScale;
    for (std::size_t i = firstBand; i < field.components.size(); ++i) {
        const auto& band = field.components[i];
        if (band.amplitude <= 1e-5 || band.wavelength <= 1e-3) continue;
        const double k = TwoPi / band.wavelength;
        const double theta = std::remainder(carrierPhase(band, x, z, field.time) + band.phase, TwoPi);
        const double amp = band.amplitude * bandScale;
        const double eta = amp * core::exact::sin(theta);
        const double slope = k * amp * core::exact::cos(theta);
        oscillation += eta;
        dhdx += band.dirX * slope;
        dhdz += band.dirZ * slope;

        // At the dispersion depth, sigma*coth(kh) = g*k/sigma. Manual
        // carriers without intrinsic frequency metadata use the deep-water proxy.
        const double surfaceVelocity = band.intrinsicOmega > 0.0
            ? Gravity * k / band.intrinsicOmega : band.speed * k;
        const double orbital = surfaceVelocity * eta;
        vx += band.dirX * orbital;
        vz += band.dirZ * orbital;
        crestEnergy += std::max(0.0, eta) * k;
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
    s.normalX = -dhdx * invN;
    s.normalY = invN;
    s.normalZ = -dhdz * invN;
    s.vx = vx;
    s.vz = vz;
    s.steepness = core::exact::hypot(dhdx, dhdz);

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

} // namespace derivean::water
