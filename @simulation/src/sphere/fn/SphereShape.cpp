// SO(3) rigid-plate rotation math and material-space signed-distance evaluation for fractured
// continental blocks on S². All fracture curves live in material rest coordinates so sibling
// blocks remain exact jigsaw complements with zero Eulerian numerical diffusion.
#include "sphere/fn/SphereTectonics.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double GoldenAngle = 2.39996322972865332;

double smoothMax(double a, double b, double k) {
    const double h = std::max(k - std::abs(a - b), 0.0) / k;
    return std::max(a, b) + h * h * k * 0.25;
}

double smoothMin(double a, double b, double k) {
    const double h = std::max(k - std::abs(a - b), 0.0) / k;
    return std::min(a, b) - h * h * k * 0.25;
}

} // namespace

Vec3 fibonacciDir(int idx, int total) {
    const double z = 1.0 - 2.0 * (double(idx) + 0.5) / double(total);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    const double phi = GoldenAngle * double(idx);
    return {r * exact::cos(phi), r * exact::sin(phi), z};
}

void tangentBasis(Vec3 axis, Vec3& north, Vec3& east) {
    const Vec3 ref = std::abs(axis.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
    north = normalized(cross(ref, axis));
    east = cross(axis, north);
}

Vec3 mulMat(const Mat3& m, Vec3 v) {
    return {dot(m.r0, v), dot(m.r1, v), dot(m.r2, v)};
}

Vec3 mulMatT(const Mat3& m, Vec3 v) {
    return m.r0 * v.x + m.r1 * v.y + m.r2 * v.z;
}

Mat3 composeMat(const Mat3& a, const Mat3& b) {
    const Vec3 c0 = mulMat(a, {b.r0.x, b.r1.x, b.r2.x});
    const Vec3 c1 = mulMat(a, {b.r0.y, b.r1.y, b.r2.y});
    const Vec3 c2 = mulMat(a, {b.r0.z, b.r1.z, b.r2.z});
    return {{c0.x, c1.x, c2.x}, {c0.y, c1.y, c2.y}, {c0.z, c1.z, c2.z}};
}

Mat3 rodriguesMat(Vec3 omega, double dt) {
    const double speed = length(omega);
    const double angle = speed * dt;
    if (angle < 1e-12) return {};
    const Vec3 k = omega * (1.0 / speed);
    const double c = exact::cos(angle), s = exact::sin(angle), t = 1.0 - c;
    return {
        {c + k.x * k.x * t,       k.x * k.y * t - k.z * s, k.x * k.z * t + k.y * s},
        {k.y * k.x * t + k.z * s, c + k.y * k.y * t,       k.y * k.z * t - k.x * s},
        {k.z * k.x * t - k.y * s, k.z * k.y * t + k.x * s, c + k.z * k.z * t},
    };
}

Mat3 orthonormalizeMat(const Mat3& m) {
    const Vec3 r0 = normalized(m.r0);
    const Vec3 r1 = normalized(m.r1 - r0 * dot(m.r1, r0));
    const Vec3 r2 = cross(r0, r1);
    return {r0, r1, r2};
}

double evalRiftSignedDist(const RiftCut& cut, Vec3 u0) {
    // Multi-scale domain-warped 3D brittle fracture path on S² in material rest coordinates `u0`
    // so rifted siblings (sign = +1 / -1) remain exact jigsaw complements without straight edges.
    const uint64_t s = cut.crackSeed;
    const double wx = 0.55 * fractalNoise3(s ^ 0x1111111ULL, u0.x * 2.1, u0.y * 2.1, u0.z * 2.1, 3, 0.55);
    const double wy = 0.55 * fractalNoise3(s ^ 0x2222222ULL, u0.x * 2.1 + 3.7, u0.y * 2.1 - 1.9, u0.z * 2.1 + 2.3, 3, 0.55);
    const double wz = 0.55 * fractalNoise3(s ^ 0x3333333ULL, u0.x * 2.1 - 2.5, u0.y * 2.1 + 4.1, u0.z * 2.1 - 1.3, 3, 0.55);
    const Vec3 uw{u0.x + wx, u0.y + wy, u0.z + wz};

    const double macro = (cut.bendAmp * 1.85) * gradientNoise3(s ^ 0x4444444ULL, uw.x * 1.9, uw.y * 1.9, uw.z * 1.9);
    const double meso  = (cut.stepAmp * 2.25) * fractalNoise3(s ^ 0x5555555ULL, uw.x * 4.2, uw.y * 4.2, uw.z * 4.2, 2, 0.56);
    const double micro = (cut.roughAmp * 1.05) * fractalNoise3(s ^ 0x9e3779b9ULL, uw.x * 8.6, uw.y * 8.6, uw.z * 8.6, 2, 0.54);
    const double base = exact::asin(std::clamp(dot(u0, cut.axis), -1.0, 1.0)) - cut.offset;
    return cut.sign * (base - (macro + meso + micro));
}

double evalBlockSignedDist(const CrustBlock& block, Vec3 u0) {
    double sd = -std::numbers::pi;
    for (const CratonLobe& lobe : block.lobes) {
        if (lobe.isBasin) continue;
        const double d = exact::acos(std::clamp(dot(u0, lobe.center), -1.0, 1.0));
        // Exact smoothMax(sd, lobeSd, 0.050) == sd reject whenever lobeSd <= sd - 0.050:
        // 3D Perlin gradientNoise3 supremum is ~1.0364, so |jag| <= 0.145 * 1.0364 < 0.155.
        const double maxR = lobe.radius * std::sqrt(std::max(lobe.aspect, 1.0 / lobe.aspect));
        if (sd >= -3.0 && maxR + 0.155 - d <= sd - 0.050) continue;
        const Vec3 tang = u0 - lobe.center * dot(u0, lobe.center);
        const double tLen = length(tang);
        double effR = lobe.radius;
        if (tLen > 1e-8) {
            const double ca = dot(tang * (1.0 / tLen), lobe.majorAxis);
            const double sa = std::sqrt(std::max(0.0, 1.0 - ca * ca));
            const double rx = lobe.radius * std::sqrt(lobe.aspect);
            const double ry = lobe.radius / std::sqrt(lobe.aspect);
            effR = 1.0 / exact::hypot(ca / rx, sa / ry);
            if (sd >= -3.0 && effR + 0.155 - d <= sd - 0.050) continue;
        }
        // Independent 3-axis domain warp (eliminates single-scalar diagonal shear) capped below L6 Nyquist.
        const double wx = 0.36 * fractalNoise3(lobe.lobeSeed ^ 0xabcdULL, u0.x * 3.1, u0.y * 3.1, u0.z * 3.1, 2, 0.54);
        const double wy = 0.36 * fractalNoise3(lobe.lobeSeed ^ 0xbcdeULL, u0.x * 3.1 + 4.3, u0.y * 3.1 - 2.1, u0.z * 3.1 + 1.7, 2, 0.54);
        const double wz = 0.36 * fractalNoise3(lobe.lobeSeed ^ 0xcdefULL, u0.x * 3.1 - 1.9, u0.y * 3.1 + 3.7, u0.z * 3.1 - 2.9, 2, 0.54);
        const double jag = 0.145 * fractalNoise3(lobe.lobeSeed, u0.x * 5.2 + wx, u0.y * 5.2 + wy, u0.z * 5.2 + wz, 3, 0.56);
        const double lobeSd = effR + jag - d;
        sd = (sd < -3.0) ? lobeSd : smoothMax(sd, lobeSd, 0.050);
    }
    for (const RiftCut& cut : block.cuts) {
        // Exact smoothMin(sd, riftSd, 0.016) == sd reject whenever riftSd >= sd + 0.016.
        const double base = exact::asin(std::clamp(dot(u0, cut.axis), -1.0, 1.0)) - cut.offset;
        const double maxPerturb = (cut.bendAmp * 1.85 + cut.stepAmp * 2.25 + cut.roughAmp * 1.05) * 1.05;
        if (cut.sign * base - maxPerturb >= sd + 0.016) continue;
        sd = smoothMin(sd, evalRiftSignedDist(cut, u0), 0.016);
    }
    return sd;
}

double evalBlockBasin(const CrustBlock& block, Vec3 u0) {
    double depth = 0.0;
    for (const CratonLobe& lobe : block.lobes) {
        if (!lobe.isBasin) continue;
        const double d = exact::acos(std::clamp(dot(u0, lobe.center), -1.0, 1.0));
        const double maxR = lobe.radius * std::sqrt(std::max(lobe.aspect, 1.0 / lobe.aspect));
        if (maxR + 0.095 - d <= 0.0) continue;
        const Vec3 tang = u0 - lobe.center * dot(u0, lobe.center);
        const double tLen = length(tang);
        double effR = lobe.radius;
        if (tLen > 1e-8) {
            const double ca = dot(tang * (1.0 / tLen), lobe.majorAxis);
            const double sa = std::sqrt(std::max(0.0, 1.0 - ca * ca));
            const double rx = lobe.radius * std::sqrt(lobe.aspect);
            const double ry = lobe.radius / std::sqrt(lobe.aspect);
            effR = 1.0 / exact::hypot(ca / rx, sa / ry);
            if (effR + 0.095 - d <= 0.0) continue;
        }
        const double jag = 0.085 * fractalNoise3(lobe.lobeSeed, u0.x * 6.5, u0.y * 6.5, u0.z * 6.5, 4, 0.56);
        const double inside = std::clamp((effR + jag - d) / std::max(0.04, effR * 0.65), 0.0, 1.0);
        depth = std::max(depth, inside * inside * (3.0 - 2.0 * inside));
    }
    return depth;
}

double evalBlockSuture(const CrustBlock& block, Vec3 u0) {
    // Traces curved intracontinental welding seams between distinct accreted craton terranes
    // (Urals, Appalachians, Carpathians, Caledonides) where two separated lobes meet inside land.
    double top1 = -10.0, top2 = -10.0;
    Vec3 c1{}, c2{};
    for (const CratonLobe& lobe : block.lobes) {
        if (lobe.isBasin) continue;
        const double d = exact::acos(std::clamp(dot(u0, lobe.center), -1.0, 1.0));
        if (d > lobe.radius * 1.65) continue;
        const Vec3 tang = u0 - lobe.center * dot(u0, lobe.center);
        const double tLen = length(tang);
        double effR = lobe.radius;
        if (tLen > 1e-8) {
            const double ca = dot(tang * (1.0 / tLen), lobe.majorAxis);
            const double sa = std::sqrt(std::max(0.0, 1.0 - ca * ca));
            const double rx = lobe.radius * std::sqrt(lobe.aspect);
            const double ry = lobe.radius / std::sqrt(lobe.aspect);
            effR = 1.0 / exact::hypot(ca / rx, sa / ry);
        }
        const double jag = 0.065 * gradientNoise3(lobe.lobeSeed ^ 0x507eULL, u0.x * 7.5, u0.y * 7.5, u0.z * 7.5);
        const double sd = effR + jag - d;
        if (sd > top1) {
            top2 = top1; c2 = c1;
            top1 = sd; c1 = lobe.center;
        } else if (sd > top2) {
            top2 = sd; c2 = lobe.center;
        }
    }
    if (top2 <= 0.005) return 0.0;
    const double sep = exact::acos(std::clamp(dot(c1, c2), -1.0, 1.0));
    if (sep < 0.34) return 0.0;
    const double widthVar = 0.018 + 0.014 * (0.5 + 0.5 * gradientNoise3(block.id * 0x9e37ULL ^ 0x507fULL, u0.x * 4.8, u0.y * 4.8, u0.z * 4.8));
    const double alongMod = 0.22 + 0.78 * std::clamp(0.5 + 0.65 * gradientNoise3(block.id * 0x85ebULL ^ 0x5080ULL, u0.x * 5.6, u0.y * 5.6, u0.z * 5.6), 0.0, 1.0);
    const double seam = exact::exp(-exact::pow((top1 - top2) / widthVar, 2.0)) * alongMod;
    const double depthIn = std::clamp((top2 - 0.005) / 0.055, 0.0, 1.0);
    const double sepW = std::clamp((sep - 0.34) / 0.16, 0.0, 1.0);
    return seam * depthIn * depthIn * (3.0 - 2.0 * depthIn) * sepW;
}

} // namespace derivean::sim
