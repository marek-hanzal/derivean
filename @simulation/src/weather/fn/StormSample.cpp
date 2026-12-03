#include "weather/fn/StormSystems.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Noise.hpp"
#include "core/type/Vec.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::weather {
namespace {

uint64_t splitMix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

} // namespace

StormContribution sampleStormSystems(const SpectralAir& air, geometry::Vec3 u) {
    StormContribution out;
    if (air.storms.empty()) return out;

    geometry::Vec3 wind{};
    double cloudNum = 0.0;
    double cloudDen = 0.0;

    for (const auto& s : air.storms) {
        if (s.intensity < 0.05) continue;
        const double cDot = dot(u, s.center);
        const double maxAng = s.radiusOuter / geometry::PlanetRadius;
        if (cDot < core::approx::cos(maxAng)) continue;

        const double ang = core::approx::acos(std::clamp(cDot, -1.0, 1.0));
        const double r = ang * geometry::PlanetRadius;
        if (r >= s.radiusOuter) continue;

        const geometry::SurfaceFrame cf = geometry::geographicFrame(s.center);
        const geometry::Vec3 delta = u - s.center * cDot;
        const double dx = dot(delta, cf.first) * geometry::PlanetRadius;  // East from storm center (m)
        const double dy = dot(delta, cf.second) * geometry::PlanetRadius; // North from storm center (m)
        const double rSafe = std::max(r, 1000.0);
        const double theta = core::approx::atan2(dy, dx);
        const double hemi = s.center.z >= 0.0 ? 1.0 : -1.0; // +1 NH (CCW), -1 SH (CW)
        const double outerFade = 1.0 - core::smoothstep(0.68 * s.radiusOuter, s.radiusOuter, r);
        const double rn = r / s.radiusMax;

        // Smooth Holland-like radial wind & pressure core profile.
        const double vMag = s.maxWind * s.intensity * (2.0 * rn / (1.0 + core::approx::pow(rn, 2.15))) * outerFade;
        const double pDrop = s.coreDropPa * s.intensity * core::approx::exp(-core::approx::pow(rn * 0.72, 1.15)) * outerFade;
        const double rx = dx / rSafe, ry = dy / rSafe;
        // Cyclonic tangential + 18° boundary-layer inward spiral convergence.
        const double tx = -hemi * ry, ty = hemi * rx;
        const double ux = tx * 0.95 - rx * 0.31;
        const double uy = ty * 0.95 - ry * 0.31;
        wind = wind + geometry::transport((cf.first * ux + cf.second * uy) * vMag, s.center, u);
        out.dPressurePa -= pDrop;
        out.vorticity += hemi * (vMag / std::max(s.radiusMax, 30000.0)) * core::approx::exp(-rn * 0.65);

        // Organic 3D spherical domain warp breaks mathematical symmetry so spiral arms & cold fronts look like
        // real GOES/Himawari satellite imagery instead of clean geometric pinwheels or boomerangs!
        const double wA = core::gradientNoise3(s.seed ^ 0x57415250ULL, u.x * 16.0, u.y * 16.0, u.z * 16.0);
        const double wB = core::gradientNoise3(s.seed ^ 0x57415251ULL, u.x * 34.0, u.y * 34.0, u.z * 34.0);
        const double wC = core::gradientNoise3(s.seed ^ 0x57415252ULL, u.x * 22.0 + 4.1, u.y * 22.0 - 2.7, u.z * 22.0 + 1.3);
        const double warpAng = 0.72 * wA + 0.34 * wB;
        const double warpRad = 1.0 + 0.28 * wC + 0.14 * wB;

        if (s.kind == StormKind::Hurricane) {
            // Asymmetric Central Dense Overcast (CDO) + clear sinking pinhole eye + ragged broken logarithmic feeder bands!
            const double rnW = rn * warpRad;
            const double eyeOpen = core::smoothstep(0.50, 0.82, s.intensity) * (1.0 - core::smoothstep(0.28, 0.65, rn));
            const double cdo = core::approx::exp(-core::approx::pow(rnW / 2.25, 1.85));
            const double ew = (rn - 1.05) / 0.58;
            const double eyewall = core::approx::exp(-ew * ew);
            const double logR = core::approx::log(std::max(rnW, 0.40));
            const double spiralArg = double(s.arms) * (theta + hemi * 2.15 * logR - s.spinPhase + warpAng * 0.85);
            const double armMask = core::smoothstep(0.18, 0.88, 0.5 + 0.5 * core::approx::cos(spiralArg) + 0.32 * wA);
            const double outerShield = (0.28 * cdo + 0.78 * armMask) * (1.0 - core::smoothstep(1.4, s.radiusOuter / s.radiusMax, rnW));
            const double cVal = std::clamp(std::max({cdo * 0.96, eyewall * 1.05, outerShield}) * (1.0 - 0.92 * eyeOpen), 0.0, 1.0);
            const double cW = std::clamp(std::max({eyeOpen * 0.96, cdo * 0.92, outerShield * 0.88}) * outerFade * s.intensity, 0.0, 0.98);
            cloudNum += cVal * cW;
            cloudDen += cW;
            const double rainPatch = std::clamp(0.55 + 0.65 * wB + 0.40 * wA, 0.0, 1.35);
            const double rainCore = eyewall * 28.0 * (0.75 + 0.35 * wB)
                                  + armMask * outerFade * core::approx::exp(-rn * 0.28) * 11.0 * rainPatch;
            out.precipMmH += rainCore * s.intensity * (1.0 - 0.96 * eyeOpen);
        } else if (s.kind == StormKind::Extratropical) {
            // Organic mid-latitude satellite comma: swirling comma head + warped trailing cold front + clear dry slot!
            const double eqY = -hemi * dy;
            double rotS = 0.0, rotC = 1.0;
            core::approx::sincos(s.frontAngle, rotS, rotC);
            const double fx = (dx * rotC - eqY * rotS) + (0.38 * wA + 0.18 * wB) * s.radiusMax;
            const double fy = (dx * rotS + eqY * rotC) + (0.32 * wC + 0.14 * wB) * s.radiusMax;
            const double commaHead = core::approx::exp(-core::approx::pow((r * warpRad) / (s.radiusMax * 2.15), 1.9));
            // Swirling hook at the head + bent arcing cold front extending equatorward & westward.
            const double frontCurveX = -0.32 * fy - 0.16 * (fy * fy) / std::max(1.0, s.radiusOuter);
            const double dFront = (fx - frontCurveX) / (s.radiusMax * (0.78 + 0.25 * wC));
            const double coldFront = core::smoothstep(-0.10 * s.radiusOuter, 0.18 * s.radiusOuter, fy)
                                   * (1.0 - core::smoothstep(0.58 * s.radiusOuter, 0.98 * s.radiusOuter, fy))
                                   * core::approx::exp(-dFront * dFront) * std::clamp(0.72 + 0.45 * wA, 0.2, 1.15);
            const double wfArg = (fy + 0.14 * fx) / (s.radiusMax * 0.95);
            const double warmFront = core::smoothstep(-0.08 * s.radiusOuter, 0.20 * s.radiusOuter, fx)
                                   * (1.0 - core::smoothstep(0.32 * s.radiusOuter, 0.66 * s.radiusOuter, fx))
                                   * core::approx::exp(-wfArg * wfArg);
            const double dsArg = (fx - frontCurveX + s.radiusMax * 1.25) / (s.radiusMax * 0.95);
            const double drySlot = core::smoothstep(0.06 * s.radiusOuter, 0.26 * s.radiusOuter, fy)
                                 * (1.0 - core::smoothstep(0.52 * s.radiusOuter, 0.88 * s.radiusOuter, fy))
                                 * core::approx::exp(-dsArg * dsArg);
            const double cCloud = std::clamp(std::max({commaHead * 0.96, coldFront * 0.92, warmFront * 0.84}), 0.0, 1.0);
            const double cW = std::clamp(std::max({commaHead * 0.88, coldFront * 0.84, warmFront * 0.72, drySlot * 0.76}) * outerFade * s.intensity, 0.0, 0.95);
            const double target = drySlot > cCloud ? 0.05 : cCloud;
            cloudNum += target * cW;
            cloudDen += cW;
            const double rainPatch = std::clamp(0.45 + 0.75 * wB + 0.45 * wC, 0.0, 1.3);
            out.precipMmH += (coldFront * 10.5 + commaHead * 5.2 + warmFront * 4.0) * rainPatch * s.intensity * outerFade;
        } else {
            // Continental severe supercell / tornado-capable mesocyclone + organic feathered downwind anvil!
            double sa = 0.0, ca = 1.0;
            core::approx::sincos(s.frontAngle, sa, ca);
            const double along = dx * ca + dy * sa + 0.28 * wA * s.radiusMax;
            const double across = -dx * sa + dy * ca + 0.34 * wC * s.radiusMax;
            const double coreArg = (r * warpRad) / (s.radiusMax * 1.20);
            const double core = core::approx::exp(-coreArg * coreArg);
            const double anvilArg = across / (s.radiusMax * (1.05 + 0.95 * std::max(0.0, along) / s.radiusOuter));
            const double anvil = core::smoothstep(-s.radiusMax * 0.5, s.radiusMax * 0.7, along)
                               * (1.0 - core::smoothstep(s.radiusOuter * 0.52, s.radiusOuter, along))
                               * core::approx::exp(-anvilArg * anvilArg);
            const double cVal = std::clamp(std::max(core, anvil * (0.78 + 0.25 * wB)), 0.0, 1.0);
            const double cW = std::clamp(cVal * outerFade * s.intensity * 0.95, 0.0, 0.96);
            cloudNum += cVal * cW;
            cloudDen += cW;
            out.precipMmH += core * 30.0 * (0.75 + 0.45 * wB) * s.intensity;
        }
    }

    const geometry::SurfaceFrame frame = geometry::geographicFrame(u);
    out.dEast = dot(wind, frame.first);
    out.dNorth = dot(wind, frame.second);
    if (cloudDen > 1e-4) {
        out.cloudTarget = std::clamp(cloudNum / cloudDen, 0.0, 1.0);
        out.cloudWeight = std::clamp(cloudDen, 0.0, 0.98);
    }
    return out;
}

SupercellTornado sampleSupercellTornado(const StormCell& sc, double timeSeconds) {
    SupercellTornado out{};
    if (sc.kind != StormKind::Supercell) return out;
    // Extrapolate both center and intensity smoothly over [centerTime, centerTime + dt] for C0 continuity (DREV-017).
    const double extrapDt = std::clamp(timeSeconds - sc.centerTime, -7200.0, 7200.0);
    const double liveIntensity = (sc.intensityRate > 0.0 && extrapDt > 0.0)
        ? std::clamp(sc.intensity + (sc.intensityTarget - sc.intensity) * (1.0 - core::exact::exp(-extrapDt * sc.intensityRate)), 0.0, 1.0)
        : sc.intensity;
    if (liveIntensity <= 0.22) return out;

    const uint64_t baseH = splitMix64(sc.seed ^ 0x544F524E41444FULL);
    const double cyclePeriod = 260.0 + double((baseH >> 12) & 127ULL) * 1.5; // 260..450 s mesocyclone cycle
    const double activeDur = cyclePeriod * 0.85;
    const int64_t cycleIdx = int64_t(std::floor(timeSeconds / cyclePeriod));
    const double cyclePhase = timeSeconds - double(cycleIdx) * cyclePeriod;
    const double u = cyclePhase / std::max(activeDur, 30.0);
    if (u < 0.0 || u >= 1.0) return out;

    const uint64_t h = splitMix64(sc.seed ^ (uint64_t(cycleIdx) * 0x9E3779B97F4A7C15ULL + 0xBF58476D1CE4E5B9ULL));
    const double az = double(h & 1023ULL) * (2.0 * std::numbers::pi / 1024.0);
    const double offsetFrac = 0.05 + 0.22 * (double((h >> 10) & 511ULL) / 511.0);
    const double offsetM = std::min(sc.radiusMax * offsetFrac, 22000.0);
    // Keep drift bearing deterministic per tornado cycle instead of mutating on parent stepStormSystems ticks (DREV-017).
    const double baseBearing = double((baseH >> 20) & 1023ULL) * (2.0 * std::numbers::pi / 1024.0);
    const double driftAng = baseBearing + (double((h >> 19) & 511ULL) / 511.0 - 0.5) * 0.75;
    const double driftSpeed = 6.0 + double((h >> 28) & 63ULL) * 0.08;
    const double peakRadius = 18.0 + double((h >> 34) & 31ULL) * 0.55;

    const geometry::Vec3 liveCenter = length(sc.steerVel) > 1e-6
        ? normalized(sc.center + sc.steerVel * (extrapDt / geometry::PlanetRadius))
        : sc.center;

    const geometry::SurfaceFrame frame = geometry::geographicFrame(liveCenter);
    const geometry::Vec3 driftDir = frame.first * core::exact::cos(driftAng) + frame.second * core::exact::sin(driftAng);
    const geometry::Vec3 rightDir = frame.first * (-core::exact::sin(driftAng)) + frame.second * core::exact::cos(driftAng);
    const double alongM = driftSpeed * cyclePhase;
    const double meanderM = core::exact::sin(cyclePhase * 0.045 + double(cycleIdx) * 1.7) * 95.0;
    const geometry::Vec3 tangentM = frame.first * (core::exact::cos(az) * offsetM)
                        + frame.second * (core::exact::sin(az) * offsetM)
                        + driftDir * alongM
                        + rightDir * meanderM;

    const double genesisWall = core::smoothstep(0.0, 0.14, u);
    const double genesisDrop = core::smoothstep(0.04, 0.22, u);
    const double deathRope = core::smoothstep(0.75, 0.98, u);
    const double deathRetract = core::smoothstep(0.82, 0.97, u);
    const double deathWall = 1.0 - core::smoothstep(0.86, 1.00, u);
    const double stormScale = std::clamp((liveIntensity - 0.22) / 0.48, 0.0, 1.0);
    const double touchdown = std::clamp(genesisDrop * (1.0 - deathRetract), 0.0, 1.0);
    const double ropeOut = std::clamp(deathRope, 0.0, 1.0);
    const double strength = std::clamp(genesisWall * deathWall * stormScale, 0.0, 1.0);
    if (strength <= 1e-5) return out;

    out.active = true;
    out.unitPos = normalized(liveCenter * geometry::PlanetRadius + tangentM);
    out.strength = strength;
    out.touchdown = touchdown;
    out.ropeOut = ropeOut;
    out.radius = peakRadius * (0.45 + 0.55 * touchdown) * (1.0 - 0.60 * ropeOut);
    out.spinSign = liveCenter.z >= 0.0 ? 1.0 : -1.0;
    return out;
}

} // namespace derivean::weather
