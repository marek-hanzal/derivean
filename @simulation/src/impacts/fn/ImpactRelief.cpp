#include "impacts/fn/Impacts.hpp"
#include "impacts/fn/ImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::impacts {

CraterReliefBounds craterReliefBounds(const ImpactCrater& c) {
    CraterReliefBounds b{};
    if (c.freshness <= 0.04 || c.radiusM <= 10.0 || c.ejectaRadiusM <= 10.0) return b;
    const double R = c.radiusM;
    const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
    const double aSemi = R * std::sqrt(ell);
    const bool complex = (2.0 * R) >= 3200.0;
    const double f = c.freshness;

    if (c.excavatedOnGrid) {
        if (!complex) return b;
        const double terrDepth = c.depthM * f;
        const double peakH = c.centralPeakM * f;
        const double ringH = c.peakRingM * f;
        // Positive lobes of peak (rho < 0.184), ring (0.40..0.56), and terraces (0.65..1.0) are disjoint;
        // negative DoG moats can overlap peak/ring or ring/terraces.
        const double terrPos = 0.06 * terrDepth * (1.0 - TerrMeanBias);
        const double terrNeg = 0.06 * terrDepth * (1.0 + TerrMeanBias);
        const double peakPos = peakH > 1.0 ? peakH : 0.0;
        const double peakNeg = peakH > 1.0 ? 0.116 * peakH : 0.0;
        const double ringPos = ringH > 1.0 ? ringH : 0.0;
        const double ringNeg = ringH > 1.0 ? 0.415 * ringH : 0.0;
        const double maxPos = std::max({peakPos, ringPos, terrPos});
        const double maxNeg = std::max(peakNeg + ringNeg, ringNeg + terrNeg);
        if (maxPos <= 0.0 && maxNeg <= 0.0) return b;
        b.activeRadiusM = std::min(aSemi, 0.99 * c.ejectaRadiusM);
        b.maxPositiveM = maxPos * 1.001;
        b.maxNegativeM = maxNeg * 1.001;
        return b;
    }

    const geometry::Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : geometry::Vec3{};
    const bool hasFlightAxis = length(fwd) > 0.5;
    const double obliq = hasFlightAxis ? smooth01(35.0, 10.0, c.impactAngleDeg) : 0.0;
    const double maxB = 1.0 + 0.30 * obliq;
    const double maxRim = c.rimHeightM * f * (0.75 + 0.25 * maxB);
    const double maxOutRim = c.rimHeightM * f * maxB;
    const double depth = c.depthM * f;
    const double peakH = c.centralPeakM * f;
    const double ringH = c.peakRingM * f;

    double inPos = maxRim;
    double inNeg = depth;
    if (complex) {
        const double terrPos = 0.06 * depth * (1.0 - TerrMeanBias);
        const double terrNeg = 0.06 * depth * (1.0 + TerrMeanBias);
        const double peakPos = peakH > 1.0 ? peakH : 0.0;
        const double ringPos = ringH > 1.0 ? ringH : 0.0;
        inPos = std::max({
            maxRim + terrPos + 0.07 * ringPos,
            std::max(peakPos, ringPos) + 0.05 * std::min(peakPos, ringPos) - depth,
        });
        inNeg = depth + terrNeg;
    }
    const double gougeNeg = (hasFlightAxis && c.impactAngleDeg < 25.0)
        ? (0.22 * depth * smooth01(25.0, 8.0, c.impactAngleDeg))
        : 0.0;
    inNeg += gougeNeg;

    const double hBal = computeOuterBalancingHeight(c, R, f, depth, peakH, ringH, obliq, hasFlightAxis);
    // max_{rho in [1, 3.1]} psi(rho) = 0.56212 at rho ~ 1.315; 0.565 is a strict upper bound.
    const double outPos = maxOutRim + (hBal > 0.0 ? 0.565 * hBal : 0.0);
    const double outNeg = (hBal < 0.0 ? 0.565 * (-hBal) : 0.0) + gougeNeg;

    b.activeRadiusM = std::min(3.1 * aSemi, 0.99 * c.ejectaRadiusM);
    b.maxPositiveM = std::max(inPos, outPos) * 1.001;
    b.maxNegativeM = std::max(inNeg, outNeg) * 1.001;
    return b;
}

ImpactRelief evaluateImpactRelief(const std::vector<ImpactCrater>& craters, geometry::Vec3 unitDir,
                                  double filterMeters, double planetAgeYears,
                                  std::span<const double> craterScales) {
    ImpactRelief out{};
    if (craters.empty()) return out;
    const geometry::Vec3 u = normalized(unitDir);
    double bestScore = 0.0;

    for (size_t idx = 0; idx < craters.size(); ++idx) {
        const ImpactCrater& c = craters[idx];
        const double reliefScale = idx < craterScales.size() ? craterScales[idx] : 1.0;
        if (c.freshness <= 0.04 || c.radiusM <= 10.0 || c.ejectaRadiusM <= 10.0) continue;
        const double cd = dot(u, c.unitDir);
        if (cd < c.cosReach) continue;

        // Nyquist anti-aliasing so sub-pixel craters fade out smoothly on coarse far-LOD cubes.
        const double mip = filterMeters > 0.0 ? smooth01(0.45 * filterMeters, 1.80 * filterMeters, c.radiusM) : 1.0;
        if (mip <= 0.002) continue;

        const double ang = core::exact::acos(std::clamp(cd, -1.0, 1.0));
        const double r = ang * geometry::PlanetRadius;
        const double R = c.radiusM;
        const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
        const double aSemi = R * std::sqrt(ell);
        const double bSemi = R / std::sqrt(ell);

        // Smooth radial outer envelope strictly vanishes before r == c.ejectaRadiusM (cd == c.cosReach),
        // preventing any C^0 cliff at the culling boundary even for elliptical oblique basins.
        const double reachStart = 0.82 * c.ejectaRadiusM;
        const double reachEnd = 0.99 * c.ejectaRadiusM;
        const double reachEnv = 1.0 - smooth01(reachStart, reachEnd, r);
        if (reachEnv <= 1e-6) continue;
        const double dReachDr = -dSmooth01(reachStart, reachEnd, r);

        // Tangent unit radial vector pointing away from crater center along S^2.
        const geometry::Vec3 rawTang = u - c.unitDir * cd;
        const double tangLen = length(rawTang);
        const geometry::Vec3 radDir = tangLen > 1e-12 ? (rawTang * (1.0 / tangLen)) : geometry::Vec3{};

        // Oblique impact tangent frame: fwd points downrange along projectile flight, side is crossrange.
        const geometry::Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : geometry::Vec3{};
        const bool hasFlightAxis = length(fwd) > 0.5;
        const geometry::Vec3 side = hasFlightAxis ? cross(c.unitDir, fwd) : geometry::Vec3{};

        double rho = r / R;
        geometry::Vec3 gradRho = radDir * (1.0 / R);
        double cosPhi = 0.0;
        double sinPhi = 0.0;
        double xPar = 0.0;
        double xPerp = 0.0;
        if (hasFlightAxis && tangLen > 1e-12) {
            cosPhi = std::clamp(dot(radDir, fwd), -1.0, 1.0);
            sinPhi = std::clamp(dot(radDir, side), -1.0, 1.0);
            xPar = r * cosPhi;
            xPerp = r * sinPhi;
            const double ux = xPar / aSemi;
            const double uy = xPerp / bSemi;
            rho = std::sqrt(ux * ux + uy * uy);
            if (rho > 1e-9) {
                gradRho = (fwd * (xPar / (aSemi * aSemi)) + side * (xPerp / (bSemi * bSemi))) * (1.0 / rho);
            }
        }
        const double rhoEff = rho;
        if (rhoEff >= 3.1) continue;

        // Oblique butterfly ejecta & asymmetric rim modulation (Schultz & Gault 1990):
        // uprange forbidden zone (cosPhi < -0.35), crossrange butterfly wings (sin^2 phi), higher downrange rim.
        const double obliq = hasFlightAxis ? smooth01(35.0, 10.0, c.impactAngleDeg) : 0.0;
        double butterfly = 1.0;
        double dButterflyDphi = 0.0;
        if (obliq > 1e-4 && tangLen > 1e-12) {
            const double rawB = 1.0 + obliq * (0.45 * (sinPhi * sinPhi - 0.5)
                                               + 0.35 * cosPhi
                                               - 0.55 * smooth01(-0.35, -0.95, cosPhi));
            butterfly = std::max(0.12, rawB);
            if (rawB > 0.12) {
                const double dForbDCos = dSmooth01(-0.35, -0.95, cosPhi);
                dButterflyDphi = obliq * (0.90 * sinPhi * cosPhi - 0.35 * sinPhi + 0.55 * dForbDCos * sinPhi);
            }
        }
        const geometry::Vec3 azimDir = (hasFlightAxis && tangLen > 1e-12) ? (side * cosPhi - fwd * sinPhi) : geometry::Vec3{};

        const double f = c.freshness * mip;
        const bool excavated = c.excavatedOnGrid;
        const double depth = excavated ? 0.0 : (c.depthM * f);
        const double terrDepth = c.depthM * f;
        const double rimH = excavated ? 0.0 : (c.rimHeightM * f * (0.75 + 0.25 * butterfly));
        const double dRimDphi = excavated ? 0.0 : (c.rimHeightM * f * 0.25 * dButterflyDphi);
        const double peakH = c.centralPeakM * f;
        const double ringH = c.peakRingM * f;

        const CraterProfileSample profile = rhoEff < 1.0
            ? evaluateInnerCraterProfile(c, R, rhoEff, f, depth, terrDepth, rimH, dRimDphi,
                                         peakH, ringH, butterfly, reachEnv, hasFlightAxis, cosPhi, planetAgeYears, out)
            : evaluateOuterEjectaProfile(c, R, rhoEff, f, depth, peakH, ringH, obliq,
                                         hasFlightAxis, butterfly, dButterflyDphi, reachEnv, out);

        double h = profile.h;
        const double dhdrho = profile.dhdrho;
        const double dhdphi = profile.dhdphi;

        // Oblique uprange entry gouge / trench for shallow impacts (theta < 25 deg, xPar < 0), C^1-ramped at xPar == 0.
        geometry::Vec3 gougeGrad{};
        if (hasFlightAxis && c.impactAngleDeg < 25.0 && xPar < 0.0 && rhoEff > 0.70 && rhoEff < 1.85) {
            const double gougeW = smooth01(25.0, 8.0, c.impactAngleDeg);
            const double upRamp = smooth01(0.0, -0.25 * aSemi, xPar);
            const double dUpRampDx = dSmooth01(0.0, -0.25 * aSemi, xPar);
            const double alongEnv = smooth01(0.70, 0.95, rhoEff) * (1.0 - smooth01(1.30, 1.85, rhoEff));
            const double crossScale = std::max(1.0, 0.34 * bSemi);
            const double crossS = xPerp / crossScale;
            const double crossEnv = core::exact::exp(-crossS * crossS);
            const double gougeDepth = 0.22 * depth * gougeW;
            const double gVal = -gougeDepth * alongEnv * crossEnv * upRamp;
            h += gVal;
            const double dAlong = dSmooth01(0.70, 0.95, rhoEff) * (1.0 - smooth01(1.30, 1.85, rhoEff))
                                - smooth01(0.70, 0.95, rhoEff) * dSmooth01(1.30, 1.85, rhoEff);
            gougeGrad = gradRho * (-gougeDepth * dAlong * crossEnv * upRamp)
                      + side * (-gougeDepth * alongEnv * crossEnv * upRamp * (-2.0 * crossS / crossScale))
                      + fwd * (-gougeDepth * alongEnv * crossEnv * dUpRampDx);
        }

        const double hEnv = h * reachEnv;
        geometry::Vec3 totalGrad = (gradRho * (dhdrho) + gougeGrad) * reachEnv;
        if (r > 1e-6 && std::abs(dhdphi) > 1e-12) {
            totalGrad = totalGrad + azimDir * ((dhdphi / r) * reachEnv);
        }
        if (tangLen > 1e-12 && std::abs(dReachDr) > 1e-12) {
            totalGrad = totalGrad + radDir * (h * dReachDr);
        }

        out.offset += hEnv * reliefScale;
        out.grad = out.grad + totalGrad * reliefScale;

        const double score = (rho < 1.0 ? 2.0 : 1.0) * (1.0 - std::min(1.0, rho / 3.1)) * c.freshness;
        if (score > bestScore) {
            bestScore = score;
            out.dominant = &c;
        }
    }
    return out;
}

} // namespace derivean::impacts
