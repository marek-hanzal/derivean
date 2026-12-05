#include "weather/fn/SpectralAirInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Noise.hpp"
#include "core/type/Vec.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::weather {

void ensureBasisCaches(const spectral::SpectralBasis& b, AirStepWorkspace& aws) {
    if (aws.cachedBasisNLat == b.nLat && aws.cachedBasisNLon == b.nLon) return;
    aws.cachedBasisNLat = b.nLat;
    aws.cachedBasisNLon = b.nLon;
    aws.invDLatBand.assign(size_t(b.nLat), 0.0);
    for (int j = 1; j < b.nLat; ++j)
        aws.invDLatBand[size_t(j)] = 1.0 / (b.lat[size_t(j - 1)] - b.lat[size_t(j)]);
    if (b.cosLon.size() != size_t(b.nLon) || b.sinLon.size() != size_t(b.nLon)) {
        aws.fallbackCosLon.resize(size_t(b.nLon));
        aws.fallbackSinLon.resize(size_t(b.nLon));
        const double dLon = (2.0 * std::numbers::pi) / double(b.nLon);
        for (int i = 0; i < b.nLon; ++i) {
            aws.fallbackCosLon[size_t(i)] = core::approx::cos(dLon * double(i));
            aws.fallbackSinLon[size_t(i)] = core::approx::sin(dLon * double(i));
        }
    }
}

void prepareStormPrecip(const SpectralAir& air, std::vector<PreparedStormPrecip>& out) {
    out.clear();
    if (air.storms.empty()) return;
    out.reserve(air.storms.size());
    for (const auto& s : air.storms) {
        if (s.intensity < 0.05) continue;
        const double maxAng = s.radiusOuter / geometry::PlanetRadius;
        const double cosMaxAng = core::approx::cos(maxAng);
        const double sinMaxAng = core::approx::sin(maxAng);
        const double cz = s.center.z;
        const double cosCLat = std::sqrt(std::max(0.0, 1.0 - cz * cz));
        const double minSinL = cz < -cosMaxAng
            ? -1.0 : std::max(-1.0, cz * cosMaxAng - cosCLat * sinMaxAng - 1.0e-6);
        const double maxSinL = cz > cosMaxAng
            ? 1.0 : std::min(1.0, cz * cosMaxAng + cosCLat * sinMaxAng + 1.0e-6);
        const geometry::SurfaceFrame cf = geometry::geographicFrame(s.center);
        double rotS = 0.0, rotC = 1.0;
        if (s.kind == StormKind::Extratropical) core::approx::sincos(s.frontAngle, rotS, rotC);
        out.push_back(PreparedStormPrecip{
            .kind = s.kind,
            .center = s.center,
            .east = cf.first,
            .north = cf.second,
            .cosMaxAng = cosMaxAng,
            .minSinL = minSinL,
            .maxSinL = maxSinL,
            .radiusMax = s.radiusMax,
            .radiusOuter = s.radiusOuter,
            .intensity = s.intensity,
            .spinPhase = s.spinPhase,
            .hemi = cz >= 0.0 ? 1.0 : -1.0,
            .rotS = rotS,
            .rotC = rotC,
            .arms = s.arms,
            .seed = s.seed,
        });
    }
}

double evalStormPrecipMmH(const PreparedStormPrecip& s, geometry::Vec3 u, double cDot) {
    const double ang = core::approx::acos(std::clamp(cDot, -1.0, 1.0));
    const double r = ang * geometry::PlanetRadius;
    if (r >= s.radiusOuter) return 0.0;

    const double wB = core::gradientNoise3(s.seed ^ 0x57415251ULL, u.x * 34.0, u.y * 34.0, u.z * 34.0);
    const double wC = core::gradientNoise3(s.seed ^ 0x57415252ULL, u.x * 22.0 + 4.1, u.y * 22.0 - 2.7, u.z * 22.0 + 1.3);
    const double warpRad = 1.0 + 0.28 * wC + 0.14 * wB;

    if (s.kind == StormKind::Supercell) {
        const double coreArg = (r * warpRad) / (s.radiusMax * 1.20);
        const double core = core::approx::exp(-coreArg * coreArg);
        return core * 30.0 * (0.75 + 0.45 * wB) * s.intensity;
    }

    const geometry::Vec3 delta = u - s.center * cDot;
    const double dx = dot(delta, s.east) * geometry::PlanetRadius;
    const double dy = dot(delta, s.north) * geometry::PlanetRadius;
    const double outerFade = 1.0 - core::smoothstep(0.68 * s.radiusOuter, s.radiusOuter, r);
    const double wA = core::gradientNoise3(s.seed ^ 0x57415250ULL, u.x * 16.0, u.y * 16.0, u.z * 16.0);

    if (s.kind == StormKind::Hurricane) {
        const double theta = core::approx::atan2(dy, dx);
        const double rn = r / s.radiusMax;
        const double warpAng = 0.72 * wA + 0.34 * wB;
        const double rnW = rn * warpRad;
        const double eyeOpen = core::smoothstep(0.50, 0.82, s.intensity) * (1.0 - core::smoothstep(0.28, 0.65, rn));
        const double ew = (rn - 1.05) / 0.58;
        const double eyewall = core::approx::exp(-ew * ew);
        const double logR = core::approx::log(std::max(rnW, 0.40));
        const double spiralArg = double(s.arms) * (theta + s.hemi * 2.15 * logR - s.spinPhase + warpAng * 0.85);
        const double armMask = core::smoothstep(0.18, 0.88, 0.5 + 0.5 * core::approx::cos(spiralArg) + 0.32 * wA);
        const double rainPatch = std::clamp(0.55 + 0.65 * wB + 0.40 * wA, 0.0, 1.35);
        const double rainCore = eyewall * 28.0 * (0.75 + 0.35 * wB)
                              + armMask * outerFade * core::approx::exp(-rn * 0.28) * 11.0 * rainPatch;
        return rainCore * s.intensity * (1.0 - 0.96 * eyeOpen);
    }

    const double eqY = -s.hemi * dy;
    const double fx = (dx * s.rotC - eqY * s.rotS) + (0.38 * wA + 0.18 * wB) * s.radiusMax;
    const double fy = (dx * s.rotS + eqY * s.rotC) + (0.32 * wC + 0.14 * wB) * s.radiusMax;
    const double commaHead = core::approx::exp(-core::approx::pow((r * warpRad) / (s.radiusMax * 2.15), 1.9));
    const double frontCurveX = -0.32 * fy - 0.16 * (fy * fy) / std::max(1.0, s.radiusOuter);
    const double dFront = (fx - frontCurveX) / (s.radiusMax * (0.78 + 0.25 * wC));
    const double coldFront = core::smoothstep(-0.10 * s.radiusOuter, 0.18 * s.radiusOuter, fy)
                           * (1.0 - core::smoothstep(0.58 * s.radiusOuter, 0.98 * s.radiusOuter, fy))
                           * core::approx::exp(-dFront * dFront) * std::clamp(0.72 + 0.45 * wA, 0.2, 1.15);
    const double wfArg = (fy + 0.14 * fx) / (s.radiusMax * 0.95);
    const double warmFront = core::smoothstep(-0.08 * s.radiusOuter, 0.20 * s.radiusOuter, fx)
                           * (1.0 - core::smoothstep(0.32 * s.radiusOuter, 0.66 * s.radiusOuter, fx))
                           * core::approx::exp(-wfArg * wfArg);
    const double rainPatch = std::clamp(0.45 + 0.75 * wB + 0.45 * wC, 0.0, 1.3);
    return (coldFront * 10.5 + commaHead * 5.2 + warmFront * 4.0) * rainPatch * s.intensity * outerFade;
}

} // namespace derivean::weather
