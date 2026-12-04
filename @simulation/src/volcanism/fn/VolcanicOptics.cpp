#include "volcanism/fn/VolcanicAsh.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "volcanism/constant/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "volcanism/type/PlinianColumn.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::volcanism {
namespace {

double kernel(const weather::VolcanicAshPuff& puff, geometry::Vec3 dir) {
    const geometry::Vec3 chord = (dir - puff.unitDir) * geometry::PlanetRadius;
    const double scaledSq = dot(chord, chord) / (puff.sigmaM * puff.sigmaM);
    return scaledSq < AshKernelExtent * AshKernelExtent
        ? core::exact::exp(-0.5 * scaledSq) / (AshKernelNormalization * puff.sigmaM * puff.sigmaM) : 0.0;
}

double verticalSigma(double horizontalSigma) { return std::clamp(0.12 * horizontalSigma, 160.0, 3000.0); }

geometry::Vec3 scaleRay(geometry::Vec3 v, geometry::Vec3 up, double radius, double height) {
    return v * (1.0 / radius) + up * (dot(v, up) * (1.0 / height - 1.0 / radius));
}

double attachedRayTau(geometry::Vec3 origin, geometry::Vec3 sun, const PlinianColumn& plume, double ventAltitude) {
    // Same compact quadratic density and vertical optical depth as the attached rendering volume.
    const double radius = plume.umbrellaRadiusM;
    const double halfHeight = std::max(1.0, plume.umbrellaThicknessM * 0.5);
    const geometry::Vec3 up = plume.umbrellaCentre;
    const geometry::Vec3 centre = up * (geometry::PlanetRadius + ventAltitude + plume.neutralHeightM);
    const geometry::Vec3 o = scaleRay(origin - centre, up, radius, halfHeight);
    const geometry::Vec3 d = scaleRay(sun, up, radius, halfHeight);
    const double a = dot(d, d);
    const double midpoint = -dot(o, d) / a;
    const geometry::Vec3 closest = o + d * midpoint;
    const double depth = 1.0 - dot(closest, closest);
    if (depth <= 0.0) return 0.0;
    const double edge = std::sqrt(depth / a);
    const double x = std::max(-1.0, -midpoint / edge);
    if (x >= 1.0) return 0.0;
    return plume.umbrellaOpticalDepth * (0.75 * depth * edge / halfHeight)
         * (2.0 / 3.0 - x * (1.0 - x * x / 3.0));
}

} // namespace

weather::VolcanicAirSample sampleVolcanicAir(const weather::SpectralAir& air, geometry::Vec3 dir, double altitude) {
    weather::VolcanicAirSample out;
    for (const auto& puff : air.volcanic.puffs) {
        const double massPerArea = puff.massKg * kernel(puff, dir);
        if (massPerArea <= 0.0) continue;
        const double sigma = verticalSigma(puff.sigmaM);
        const double height = (puff.altitudeM - altitude) / sigma;
        out.opticalDepth += AshGrains[puff.grain].extinctionM2Kg * massPerArea
                          * 0.5 * core::exact::erfc(-height / std::sqrt(2.0));
        if (std::abs(height) < 4.0) out.ashKgM3 += massPerArea * core::exact::exp(-0.5 * height * height)
                                               / (std::sqrt(2.0 * std::numbers::pi) * sigma);
    }
    return out;
}

weather::VolcanicCloud volcanicAshCloudAt(const weather::SpectralAir& air, geometry::Vec3 observer) {
    const weather::VolcanicAshPuff* strongest = nullptr;
    double strongestSignal = 0.0;
    for (const auto& puff : air.volcanic.puffs) {
        const geometry::Vec3 chord = (puff.unitDir - observer) * geometry::PlanetRadius;
        const double distSq = dot(chord, chord);
        const double signal = AshGrains[puff.grain].extinctionM2Kg * puff.massKg / (distSq + puff.sigmaM * puff.sigmaM);
        if (distSq < 420'000.0 * 420'000.0 && signal > strongestSignal) strongest = &puff, strongestSignal = signal;
    }
    if (!strongest) return {};
    geometry::Vec3 centre{};
    double total = 0.0, altitude = 0.0, horizontal = 0.0, vertical = 0.0;
    for (const auto& puff : air.volcanic.puffs) {
        if (puff.source != strongest->source) continue;
        const geometry::Vec3 chord = (puff.unitDir - strongest->unitDir) * geometry::PlanetRadius;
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

double volcanicSunTransmissionAt(const weather::SpectralAir& air, std::span<const seismology::GeoEvent> sources,
                                 geometry::Vec3 dir, double altitude, geometry::Vec3 sun, double time) {
    if (dot(sun, dir) <= 0.0 || (sources.empty() && air.volcanic.puffs.empty())) return 1.0;
    const geometry::Vec3 origin = dir * (geometry::PlanetRadius + altitude);
    struct YoungUmbrella {
        PlinianColumn plume;
        double altitude{}, tau{}, transportedTau{};
        uint64_t source{};
    };
    std::vector<YoungUmbrella> attached;
    for (const seismology::GeoEvent& source : sources) {
        if (source.kind != seismology::GeoEventKind::Eruption || source.submarine) continue;
        const geometry::Vec3 vent = source.unitDir * (geometry::PlanetRadius + source.ventElevationM);
        const geometry::Vec3 separation = vent - origin;
        const geometry::Vec3 normal = separation - sun * std::max(0.0, dot(separation, sun));
        if (dot(normal, normal) > 130'000.0 * 130'000.0) continue;
        const auto plume = volcanicPlumeAt(air, source, time);
        if (plume.umbrellaRadiusM <= 0.0 || plume.umbrellaOpticalDepth <= 0.0) continue;
        const double tau = attachedRayTau(origin, sun, plume, source.ventElevationM);
        if (tau > 0.0) attached.push_back({plume, source.ventElevationM + plume.neutralHeightM, tau, 0.0, source.id});
    }
    double total = 0.0;
    for (const auto& puff : air.volcanic.puffs) {
        const double sigmaZ = verticalSigma(puff.sigmaM);
        const geometry::Vec3 centre = puff.unitDir * (geometry::PlanetRadius + puff.altitudeM);
        const geometry::Vec3 o = scaleRay(origin - centre, puff.unitDir, puff.sigmaM, sigmaZ);
        const geometry::Vec3 d = scaleRay(sun, puff.unitDir, puff.sigmaM, sigmaZ);
        const double a = dot(d, d);
        const double midpoint = -dot(o, d) / a;
        const geometry::Vec3 rayClosest = o + d * std::max(0.0, midpoint);
        if (dot(rayClosest, rayClosest) >= AshKernelExtent * AshKernelExtent) continue;
        // Exact Gaussian ray integral requires unclamped perpendicular distance |o + midpoint*d|^2.
        const geometry::Vec3 perpClosest = o + d * midpoint;
        const double perpSq = dot(perpClosest, perpClosest);
        const double peak = AshGrains[puff.grain].extinctionM2Kg * puff.massKg / (AshKernelNormalization * puff.sigmaM * puff.sigmaM);
        const double tau = peak * core::exact::exp(-0.5 * perpSq) * 0.5 * core::exact::erfc(-midpoint * std::sqrt(0.5 * a))
                         / (sigmaZ * std::sqrt(a));
        const auto sameUmbrella = std::find_if(attached.begin(), attached.end(), [&](const YoungUmbrella& young) {
            if (young.source != puff.source || std::abs(young.altitude - puff.altitudeM) > young.plume.umbrellaThicknessM) return false;
            const geometry::Vec3 chord = (puff.unitDir - young.plume.umbrellaCentre) * geometry::PlanetRadius;
            return dot(chord, chord) < young.plume.umbrellaRadiusM * young.plume.umbrellaRadiusM;
        });
        if (sameUmbrella == attached.end()) total += tau;
        else sameUmbrella->transportedTau += tau;
    }
    for (const YoungUmbrella& young : attached) total += std::max(young.tau, young.transportedTau);
    return core::exact::exp(-std::min(20.0, total));
}

} // namespace derivean::volcanism
