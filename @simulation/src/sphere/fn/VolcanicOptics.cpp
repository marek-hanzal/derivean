#include "sphere/fn/VolcanicAsh.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/constant/VolcanicAsh.hpp"
#include "sphere/fn/VolcanicSource.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

double kernel(const VolcanicAshPuff& puff, Vec3 dir) {
    const Vec3 chord = (dir - puff.unitDir) * PlanetRadius;
    const double scaledSq = dot(chord, chord) / (puff.sigmaM * puff.sigmaM);
    return scaledSq < AshKernelExtent * AshKernelExtent
        ? exact::exp(-0.5 * scaledSq) / (AshKernelNormalization * puff.sigmaM * puff.sigmaM) : 0.0;
}

double verticalSigma(double horizontalSigma) { return std::clamp(0.12 * horizontalSigma, 160.0, 3000.0); }

Vec3 scaleRay(Vec3 v, Vec3 up, double radius, double height) {
    return v * (1.0 / radius) + up * (dot(v, up) * (1.0 / height - 1.0 / radius));
}

double attachedRayTau(Vec3 origin, Vec3 sun, const PlinianColumn& plume, double ventAltitude) {
    // Same compact quadratic density and vertical optical depth as the attached rendering volume.
    const double radius = plume.umbrellaRadiusM;
    const double halfHeight = std::max(1.0, plume.umbrellaThicknessM * 0.5);
    const Vec3 up = plume.umbrellaCentre;
    const Vec3 centre = up * (PlanetRadius + ventAltitude + plume.neutralHeightM);
    const Vec3 o = scaleRay(origin - centre, up, radius, halfHeight);
    const Vec3 d = scaleRay(sun, up, radius, halfHeight);
    const double a = dot(d, d);
    const double midpoint = -dot(o, d) / a;
    const Vec3 closest = o + d * midpoint;
    const double depth = 1.0 - dot(closest, closest);
    if (depth <= 0.0) return 0.0;
    const double edge = std::sqrt(depth / a);
    const double x = std::max(-1.0, -midpoint / edge);
    if (x >= 1.0) return 0.0;
    return plume.umbrellaOpticalDepth * (0.75 * depth * edge / halfHeight)
         * (2.0 / 3.0 - x * (1.0 - x * x / 3.0));
}

} // namespace

VolcanicAirSample sampleVolcanicAir(const SpectralAir& air, Vec3 dir, double altitude) {
    VolcanicAirSample out;
    for (const auto& puff : air.volcanic.puffs) {
        const double massPerArea = puff.massKg * kernel(puff, dir);
        if (massPerArea <= 0.0) continue;
        const double sigma = verticalSigma(puff.sigmaM);
        const double height = (puff.altitudeM - altitude) / sigma;
        out.opticalDepth += AshGrains[puff.grain].extinctionM2Kg * massPerArea
                          * 0.5 * exact::erfc(-height / std::sqrt(2.0));
        if (std::abs(height) < 4.0) out.ashKgM3 += massPerArea * exact::exp(-0.5 * height * height)
                                               / (std::sqrt(2.0 * std::numbers::pi) * sigma);
    }
    return out;
}

VolcanicCloud volcanicAshCloudAt(const SpectralAir& air, Vec3 observer) {
    const VolcanicAshPuff* strongest = nullptr;
    double strongestSignal = 0.0;
    for (const auto& puff : air.volcanic.puffs) {
        const Vec3 chord = (puff.unitDir - observer) * PlanetRadius;
        const double distSq = dot(chord, chord);
        const double signal = AshGrains[puff.grain].extinctionM2Kg * puff.massKg / (distSq + puff.sigmaM * puff.sigmaM);
        if (distSq < 420'000.0 * 420'000.0 && signal > strongestSignal) strongest = &puff, strongestSignal = signal;
    }
    if (!strongest) return {};
    Vec3 centre{};
    double total = 0.0, altitude = 0.0, horizontal = 0.0, vertical = 0.0;
    for (const auto& puff : air.volcanic.puffs) {
        if (puff.source != strongest->source) continue;
        const Vec3 chord = (puff.unitDir - strongest->unitDir) * PlanetRadius;
        const double z = puff.altitudeM - strongest->altitudeM;
        const double distance = dot(chord, chord);
        const double localReach = std::clamp(3.5 * strongest->sigmaM, 14'000.0, 60'000.0);
        if (distance > localReach * localReach) continue;
        const double ext = AshGrains[puff.grain].extinctionM2Kg * puff.massKg;
        centre = centre + puff.unitDir * ext;
        altitude += puff.altitudeM * ext;
        horizontal += (puff.sigmaM * puff.sigmaM + 0.5 * distance) * ext;
        const double sigmaZ = verticalSigma(puff.sigmaM);
        vertical += (sigmaZ * sigmaZ + z * z) * ext;
        total += ext;
    }
    const double sigmaM = std::sqrt(horizontal / total);
    return {normalized(centre), altitude / total, 2.5 * sigmaM, 2.5 * std::sqrt(vertical / total),
            total / (AshKernelNormalization * sigmaM * sigmaM), strongest->source};
}

double volcanicSunTransmissionAt(const SpectralAir& air, std::span<const GeoEvent> sources,
                                 Vec3 dir, double altitude, Vec3 sun, double time) {
    if (dot(sun, dir) <= 0.0 || (sources.empty() && air.volcanic.puffs.empty())) return 1.0;
    const Vec3 origin = dir * (PlanetRadius + altitude);
    struct YoungUmbrella {
        PlinianColumn plume;
        double altitude{}, tau{}, transportedTau{};
        uint64_t source{};
    };
    std::vector<YoungUmbrella> attached;
    for (const GeoEvent& source : sources) {
        if (source.kind != GeoEventKind::Eruption || source.submarine) continue;
        const Vec3 vent = source.unitDir * (PlanetRadius + source.ventElevationM);
        const Vec3 separation = vent - origin;
        const Vec3 normal = separation - sun * std::max(0.0, dot(separation, sun));
        if (dot(normal, normal) > 130'000.0 * 130'000.0) continue;
        const auto plume = volcanicPlumeAt(air, source, time);
        if (plume.umbrellaRadiusM <= 0.0 || plume.umbrellaOpticalDepth <= 0.0) continue;
        const double tau = attachedRayTau(origin, sun, plume, source.ventElevationM);
        if (tau > 0.0) attached.push_back({plume, source.ventElevationM + plume.neutralHeightM, tau, 0.0, source.id});
    }
    double total = 0.0;
    for (const auto& puff : air.volcanic.puffs) {
        const double sigmaZ = verticalSigma(puff.sigmaM);
        const Vec3 centre = puff.unitDir * (PlanetRadius + puff.altitudeM);
        const Vec3 o = scaleRay(origin - centre, puff.unitDir, puff.sigmaM, sigmaZ);
        const Vec3 d = scaleRay(sun, puff.unitDir, puff.sigmaM, sigmaZ);
        const double a = dot(d, d);
        const double midpoint = -dot(o, d) / a;
        const Vec3 closest = o + d * std::max(0.0, midpoint);
        const double scaledSq = dot(closest, closest);
        if (scaledSq >= AshKernelExtent * AshKernelExtent) continue;
        const double peak = AshGrains[puff.grain].extinctionM2Kg * puff.massKg / (AshKernelNormalization * puff.sigmaM * puff.sigmaM);
        const double tau = peak * exact::exp(-0.5 * scaledSq) * 0.5 * exact::erfc(-midpoint * std::sqrt(0.5 * a))
                         / (sigmaZ * std::sqrt(a));
        const auto sameUmbrella = std::find_if(attached.begin(), attached.end(), [&](const YoungUmbrella& young) {
            if (young.source != puff.source || std::abs(young.altitude - puff.altitudeM) > young.plume.umbrellaThicknessM) return false;
            const Vec3 chord = (puff.unitDir - young.plume.umbrellaCentre) * PlanetRadius;
            return dot(chord, chord) < young.plume.umbrellaRadiusM * young.plume.umbrellaRadiusM;
        });
        if (sameUmbrella == attached.end()) total += tau;
        else sameUmbrella->transportedTau += tau;
    }
    for (const YoungUmbrella& young : attached) total += std::max(young.tau, young.transportedTau);
    return exact::exp(-std::min(20.0, total));
}

} // namespace derivean::sim
