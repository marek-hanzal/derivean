#include "impacts/fn/ImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::impacts {
namespace {

struct BalanceCacheKey {
    double radiusM{}, ejectaRadiusM{}, cosReach{}, ell{}, impactAngleDeg{};
    bool hasFlightAxis{};
    bool operator==(const BalanceCacheKey&) const = default;
};

struct BalanceIntegrals { double iDepth{}, iRim{}, iPeak{}, iRing{}, iPsi{}; };
struct BalanceCacheWay { bool valid{}; BalanceCacheKey key{}; BalanceIntegrals integrals{}; };

constexpr size_t kCacheSets = 16;
struct BalanceCache {
    std::array<std::array<BalanceCacheWay, 2>, kCacheSets> sets{};
    std::array<uint8_t, kCacheSets> nextVictim{};
};

BalanceCache& balanceCache() { static thread_local BalanceCache tls; return tls; }

size_t hashBalanceKey(const BalanceCacheKey& k) {
    uint64_t h = 0xcbf29ce484222325ULL;
    auto mix = [&](uint64_t v) { h = (h ^ v) * 0x100000001b3ULL; };
    mix(std::bit_cast<uint64_t>(k.radiusM));
    mix(std::bit_cast<uint64_t>(k.ejectaRadiusM));
    mix(std::bit_cast<uint64_t>(k.cosReach));
    mix(std::bit_cast<uint64_t>(k.ell));
    mix(std::bit_cast<uint64_t>(k.impactAngleDeg));
    mix(uint64_t(k.hasFlightAxis));
    return size_t((h ^ (h >> 32)) & (kCacheSets - 1));
}

double rawButterfly(double obliq, double cosPhi, double sinPhi) {
    return 1.0 + obliq * (0.45 * (sinPhi * sinPhi - 0.5) + 0.35 * cosPhi - 0.55 * smooth01(-0.35, -0.95, cosPhi));
}

// Integrates un-excavated crater relief basis terms and the outer balancing apron psi(rho)
// over the exact 2D spherical footprint in elliptical coordinates (rho, alpha), including
// elliptical stretch, actual radial reachEnv(r) cutoff, butterfly modulation, and oblique
// uprange entry gouge. Mirror symmetry across the flight axis restricts alpha to [0, pi].
BalanceIntegrals computeBalanceIntegrals(const BalanceCacheKey& key) {
    BalanceIntegrals out{};
    const double R = key.radiusM, ell = key.ell, sqrtEll = std::sqrt(ell);
    const double aSemi = R * sqrtEll, bSemi = R / sqrtEll;
    const double crossScale = std::max(1.0, 0.34 * bSemi);
    const bool complex = (2.0 * R) >= 3200.0;
    const double obliq = key.hasFlightAxis ? smooth01(35.0, 10.0, key.impactAngleDeg) : 0.0;
    const bool gougeActive = key.hasFlightAxis && key.impactAngleDeg < 25.0;
    const double gougeW = gougeActive ? smooth01(25.0, 8.0, key.impactAngleDeg) : 0.0;

    const double rReachStart = 0.82 * key.ejectaRadiusM, rReachEnd = 0.99 * key.ejectaRadiusM;
    const double rCosCut = core::exact::acos(std::clamp(key.cosReach, -1.0, 1.0)) * geometry::PlanetRadius;
    const double rHardMax = std::min({rReachEnd, rCosCut, std::numbers::pi * geometry::PlanetRadius});
    if (rHardMax <= 1e-6 || R <= 1e-6) return out;

    static constexpr double GlX[4] = {-0.86113631159405257, -0.33998104358485626, 0.33998104358485626, 0.86113631159405257};
    static constexpr double GlW[4] = {0.34785484513745386, 0.65214515486254614, 0.65214515486254614, 0.34785484513745386};

    const auto integrateRay = [&](double alpha, double wAlpha) {
        const double cosA = core::exact::cos(alpha), sinA = core::exact::sin(alpha);
        const double ellScale = std::sqrt(ell * cosA * cosA + (sinA * sinA) / ell);
        const double rhoToR = R * ellScale;
        const double rhoMax = std::min(3.1, rHardMax / rhoToR);
        if (rhoMax <= 1e-9) return;

        const double cosPhi = std::clamp((sqrtEll * cosA) / ellScale, -1.0, 1.0);
        const double sinPhi = std::clamp((sinA / sqrtEll) / ellScale, -1.0, 1.0);
        const double butterfly = obliq > 1e-4 ? std::max(0.12, rawButterfly(obliq, cosPhi, sinPhi)) : 1.0;
        const double rimFactor = 0.75 + 0.25 * butterfly;

        double knots[24];
        int nK = 0;
        auto pushK = [&](double v) { if (v > 1e-9 && v < rhoMax - 1e-9) knots[nK++] = v; };
        knots[nK++] = 0.0; knots[nK++] = rhoMax;
        pushK(1.0); pushK(rReachStart / rhoToR);
        if (complex) for (double v : {0.18, 0.35, 0.50, 0.62, 0.65, 0.78, 0.92}) pushK(v);
        const bool rayGouge = gougeActive && cosA < -1e-9;
        if (rayGouge) { for (double v : {0.70, 0.95, 1.30, 1.85}) pushK(v); pushK(-0.25 / cosA); }
        if (rhoMax > 1.0) for (double v : {1.35, 1.45, 2.2}) pushK(v);
        std::sort(knots, knots + nK);

        for (int seg = 0; seg + 1 < nK; ++seg) {
            const double a = knots[seg], b = knots[seg + 1];
            if (b - a <= 1e-11) continue;
            const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
            for (int q = 0; q < 4; ++q) {
                const double rq = mid + half * GlX[q], r = rq * rhoToR;
                const double reachEnv = 1.0 - smooth01(rReachStart, rReachEnd, r);
                if (reachEnv <= 1e-6) continue;
                const double ang = r / geometry::PlanetRadius;
                const double sinc = ang > 1e-7 ? (core::exact::sin(ang) / ang) : (1.0 - (ang * ang) / 6.0);
                const double w = wAlpha * half * GlW[q] * rq * sinc * reachEnv;

                if (rq < 1.0) {
                    if (!complex) {
                        const double t = rq * rq;
                        out.iDepth += w * (-(1.0 - t));
                        out.iRim += w * (rimFactor * t * t);
                    } else {
                        const double wallT = smooth01(0.62, 1.0, rq);
                        out.iDepth += w * (-(1.0 - wallT));
                        out.iRim += w * (rimFactor * wallT);
                        if (rq > 0.65) {
                            const double terrArg = std::clamp((rq - 0.65) / 0.35, 0.0, 1.0) * 2.0 * std::numbers::pi;
                            const double terrEnv = smooth01(0.65, 0.78, rq) * (1.0 - smooth01(0.92, 1.0, rq));
                            out.iDepth += w * (0.06 * (core::exact::sin(terrArg) - TerrMeanBias) * terrEnv);
                        }
                        if (rq < 0.50) { const double u = rq / 0.14; out.iPeak += w * core::exact::exp(-u * u); }
                        if (rq > 0.18 && rq < 0.78) { const double u = (rq - 0.48) / 0.085; out.iRing += w * core::exact::exp(-u * u); }
                    }
                } else {
                    const double taper = 1.0 - smooth01(2.2, 3.1, rq);
                    const double invRho2 = 1.0 / (rq * rq), invRho3 = invRho2 / rq;
                    const double outFactor = rimFactor + smooth01(1.0, 1.45, rq) * 0.75 * (butterfly - 1.0);
                    out.iRim += w * (outFactor * invRho3 * taper);
                    out.iPsi += w * (smooth01(1.0, 1.35, rq) * taper * invRho2);
                }

                if (rayGouge && rq > 0.70 && rq < 1.85) {
                    const double upRamp = smooth01(0.0, -0.25 * aSemi, aSemi * rq * cosA);
                    const double alongEnv = smooth01(0.70, 0.95, rq) * (1.0 - smooth01(1.30, 1.85, rq));
                    const double crossS = (bSemi * rq * sinA) / crossScale;
                    out.iDepth += w * (-0.22 * gougeW * alongEnv * core::exact::exp(-crossS * crossS) * upRamp);
                }
            }
        }
    };

    if (!key.hasFlightAxis || (ell <= 1.0 + 1e-9 && obliq <= 1e-4 && !gougeActive)) {
        integrateRay(0.0, 1.0);
        return out;
    }

    double aKnots[16];
    int nA = 0;
    auto pushA = [&](double v) { if (v > 1e-6 && v < std::numbers::pi - 1e-6) aKnots[nA++] = v; };
    aKnots[nA++] = 0.0; aKnots[nA++] = 0.5 * std::numbers::pi; aKnots[nA++] = std::numbers::pi;
    if (obliq > 1e-4) {
        auto alphaOfCosPhi = [&](double cPhi) {
            return core::exact::atan2(ell * std::sqrt(std::max(0.0, 1.0 - cPhi * cPhi)), cPhi);
        };
        pushA(alphaOfCosPhi(-0.35));
        pushA(alphaOfCosPhi(-0.95));
        if (rawButterfly(obliq, -1.0, 0.0) < 0.12) {
            double lo = -1.0, hi = -0.35;
            for (int it = 0; it < 16; ++it) {
                const double m = 0.5 * (lo + hi);
                if (rawButterfly(obliq, m, std::sqrt(std::max(0.0, 1.0 - m * m))) < 0.12) lo = m; else hi = m;
            }
            pushA(alphaOfCosPhi(0.5 * (lo + hi)));
        }
    }
    if (ell > 1.0 + 1e-9) {
        const double invEll = 1.0 / ell;
        for (double targetR : {rReachStart, rHardMax}) {
            const double sTarget = targetR / (3.1 * R);
            const double c2 = (sTarget * sTarget - invEll) / (ell - invEll);
            if (c2 > 1e-6 && c2 < 1.0 - 1e-6) {
                const double aCut = core::exact::acos(std::sqrt(c2));
                pushA(aCut); pushA(std::numbers::pi - aCut);
            }
        }
    }
    std::sort(aKnots, aKnots + nA);

    const double maxSpan = gougeActive ? 0.35 : 0.55;
    for (int seg = 0; seg + 1 < nA; ++seg) {
        const double a0 = aKnots[seg], a1 = aKnots[seg + 1];
        if (a1 - a0 <= 1e-6) continue;
        const int nSub = std::max(1, int((a1 - a0) / maxSpan) + 1);
        const double step = (a1 - a0) / double(nSub);
        for (int sub = 0; sub < nSub; ++sub) {
            const double mid = a0 + (double(sub) + 0.5) * step, half = 0.5 * step;
            for (int q = 0; q < 4; ++q) integrateRay(mid + half * GlX[q], half * GlW[q]);
        }
    }
    return out;
}

} // namespace

double computeOuterBalancingHeight(const ImpactCrater& c, double R, double f,
                                   double depth, double peakH, double ringH,
                                   double obliq, bool hasFlightAxis) {
    (void)obliq;
    const BalanceCacheKey key{
        R, c.ejectaRadiusM, c.cosReach,
        hasFlightAxis ? std::clamp(c.ellipticity, 1.0, 2.4) : 1.0,
        c.impactAngleDeg, hasFlightAxis,
    };
    auto& cache = balanceCache();
    const size_t setIdx = hashBalanceKey(key);
    auto& set = cache.sets[setIdx];
    const BalanceIntegrals* found = nullptr;
    for (size_t w = 0; w < 2; ++w) {
        if (set[w].valid && set[w].key == key) {
            found = &set[w].integrals;
            cache.nextVictim[setIdx] = uint8_t(1 - w);
            break;
        }
    }
    if (!found) {
        const size_t v = cache.nextVictim[setIdx];
        set[v] = {true, key, computeBalanceIntegrals(key)};
        cache.nextVictim[setIdx] = uint8_t(1 - v);
        found = &set[v].integrals;
    }
    const double num = depth * found->iDepth + (c.rimHeightM * f) * found->iRim
                     + (peakH > 1.0 ? peakH * found->iPeak : 0.0)
                     + (ringH > 1.0 ? ringH * found->iRing : 0.0);
    return found->iPsi > 1e-12 ? (-num / found->iPsi) : 0.0;
}

} // namespace derivean::impacts
