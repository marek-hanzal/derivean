#include "impacts/fn/ImpactInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "mantle/constant/Mantle.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::impacts {
namespace {

constexpr double kSecondsPerYear = astronomy::JulianYear;
constexpr double kRockThermalDiff = mantle::SilicateThermalDiffusivity;

// Zero-mean DoG constants for already-excavated complex crater central peak and peak ring.
constexpr double ExcPeakBeta = 0.27400460794354503;
constexpr double ExcRingBeta = 0.52126484957024877;

} // namespace

CraterProfileSample evaluateInnerCraterProfile(
    const ImpactCrater& c, double R, double rhoEff, double f,
    double depth, double terrDepth, double rimH, double dRimDphi,
    double peakH, double ringH, double butterfly, double reachEnv,
    bool hasFlightAxis, double cosPhi, double planetAgeYears,
    ImpactRelief& out) {
    (void)f;
    CraterProfileSample s{};
    const bool excavated = c.excavatedOnGrid;
    const bool complex = (2.0 * R) >= 3200.0;
    if (!complex) {
        if (!excavated) {
            // Simple bowl crater: smooth parabolic cavity rising to asymmetric rimH at rho = 1.
            const double t = rhoEff * rhoEff;
            s.h = -depth * (1.0 - t) + rimH * t * t;
            s.dhdrho = 2.0 * depth * rhoEff + 4.0 * rimH * t * rhoEff;
            s.dhdphi = dRimDphi * t * t;
        }
    } else {
        // Complex terraced crater: flat melt-sheet floor, steep slumped inner wall, raised rim.
        if (!excavated) {
            const double wallT = smooth01(0.62, 1.0, rhoEff);
            const double dWall = dSmooth01(0.62, 1.0, rhoEff);
            s.h = -depth * (1.0 - wallT) + rimH * wallT;
            s.dhdrho = (depth + rimH) * dWall;
            s.dhdphi = dRimDphi * wallT;
        }
        // Zero-net-volume slumped inner-wall terraces with exact product-rule slope derivative.
        const double terrArg = std::clamp((rhoEff - 0.65) / 0.35, 0.0, 1.0) * 2.0 * std::numbers::pi;
        const double terrRise = smooth01(0.65, 0.78, rhoEff);
        const double dTerrRise = dSmooth01(0.65, 0.78, rhoEff);
        const double terrFall = 1.0 - smooth01(0.92, 1.0, rhoEff);
        const double dTerrFall = -dSmooth01(0.92, 1.0, rhoEff);
        const double terrEnv = terrRise * terrFall;
        const double dTerrEnv = dTerrRise * terrFall + terrRise * dTerrFall;
        const double terrace = 0.06 * terrDepth * (core::exact::sin(terrArg) - TerrMeanBias);
        const double dTerrace = (rhoEff > 0.65 && rhoEff < 1.0)
            ? (0.06 * terrDepth * core::exact::cos(terrArg) * (2.0 * std::numbers::pi / 0.35))
            : 0.0;
        s.h += terrace * terrEnv;
        s.dhdrho += dTerrace * terrEnv + terrace * dTerrEnv;

        // Central rebound peak inside rho < 0.50 (zero-mean DoG when already excavated on L5).
        if (peakH > 1.0 && rhoEff < 0.50) {
            const double u = rhoEff / 0.14;
            const double e1 = core::exact::exp(-u * u);
            if (!excavated) {
                s.h += peakH * e1;
                s.dhdrho += peakH * e1 * (-2.0 * u / 0.14);
            } else {
                const double e2 = core::exact::exp(-0.25 * u * u);
                const double cut = 1.0 - smooth01(0.38, 0.50, rhoEff);
                const double dCut = -dSmooth01(0.38, 0.50, rhoEff);
                const double invNorm = 1.0 / (1.0 - ExcPeakBeta);
                const double gVal = (e1 - ExcPeakBeta * e2) * invNorm;
                const double dGDrho = (e1 * (-2.0 * u) - ExcPeakBeta * e2 * (-0.5 * u)) * (invNorm / 0.14);
                s.h += peakH * gVal * cut;
                s.dhdrho += peakH * (dGDrho * cut + gVal * dCut);
            }
        }
        // Inner peak-ring ridge at rho ~ 0.48 for multi-ring basins (D >= 25 km).
        if (ringH > 1.0 && rhoEff > 0.18 && rhoEff < 0.78) {
            const double u = (rhoEff - 0.48) / 0.085;
            const double e1 = core::exact::exp(-u * u);
            if (!excavated) {
                s.h += ringH * e1;
                s.dhdrho += ringH * e1 * (-2.0 * u / 0.085);
            } else {
                const double e2 = core::exact::exp(-0.25 * u * u);
                const double rRise = smooth01(0.18, 0.28, rhoEff);
                const double dRRise = dSmooth01(0.18, 0.28, rhoEff);
                const double rFall = 1.0 - smooth01(0.68, 0.78, rhoEff);
                const double dRFall = -dSmooth01(0.68, 0.78, rhoEff);
                const double cut = rRise * rFall;
                const double dCut = dRRise * rFall + rRise * dRFall;
                const double invNorm = 1.0 / (1.0 - ExcRingBeta);
                const double gVal = (e1 - ExcRingBeta * e2) * invNorm;
                const double dGDrho = (e1 * (-2.0 * u) - ExcRingBeta * e2 * (-0.5 * u)) * (invNorm / 0.085);
                s.h += ringH * gVal * cut;
                s.dhdrho += ringH * (dGDrho * cut + gVal * dCut);
            }
        }
    }
    const double floorMelt = (1.0 - smooth01(0.55, 0.88, rhoEff)) * c.freshness * reachEnv;
    out.meltSheet = std::max(out.meltSheet, floorMelt);
    out.ejecta = std::max(out.ejecta, smooth01(0.82, 1.0, rhoEff) * butterfly * c.freshness * reachEnv);

    // Carslaw & Jaeger (1959) 1D conductive cooling of a finite-thickness floor melt sheet (surface flux decay).
    if (planetAgeYears >= c.formedAtYears && c.meltThicknessM > 1.0 && floorMelt > 0.02) {
        const double ageSec = std::max(60.0, (planetAgeYears - c.formedAtYears) * kSecondsPerYear);
        const double uDiff = c.meltThicknessM / (2.0 * std::sqrt(kRockThermalDiff * ageSec));
        const double coolFrac = core::exact::erf(uDiff) * (1.0 - core::exact::exp(-std::min(40.0, uDiff * uDiff)));
        out.residualHeatK = std::max(out.residualHeatK, 350.0 * coolFrac * floorMelt);
    }

    // Arrested unvaporized meteorite/core exposure near the downrange floor end (Pierazzo & Melosh 2000).
    if (c.survivingMassKg > 1.0e4 && rhoEff < 0.55) {
        const double downBias = hasFlightAxis ? smooth01(-0.1, 0.75, cosPhi) : 1.0;
        const double coreSpot = (1.0 - smooth01(0.08, 0.36, std::abs(rhoEff - 0.25))) * downBias * c.freshness * reachEnv;
        if (coreSpot > out.meteoriteCore) {
            out.meteoriteCore = coreSpot;
            out.meteoriteCoreKind = c.kind;
        }
    }
    return s;
}

CraterProfileSample evaluateOuterEjectaProfile(
    const ImpactCrater& c, double R, double rhoEff, double f,
    double depth, double peakH, double ringH, double obliq,
    bool hasFlightAxis, double butterfly, double dButterflyDphi, double reachEnv,
    ImpactRelief& out) {
    CraterProfileSample s{};
    const double taper = 1.0 - smooth01(2.2, 3.1, rhoEff);
    const double dTaper = -dSmooth01(2.2, 3.1, rhoEff);
    const double invRho3 = 1.0 / (rhoEff * rhoEff * rhoEff);
    if (!c.excavatedOnGrid) {
        const double outBlend = smooth01(1.0, 1.45, rhoEff);
        const double dOutBlend = dSmooth01(1.0, 1.45, rhoEff);
        const double rimFactor = 0.75 + 0.25 * butterfly;
        const double outFactor = rimFactor + outBlend * 0.75 * (butterfly - 1.0);
        const double dOutFactorDrho = dOutBlend * 0.75 * (butterfly - 1.0);
        const double dOutFactorDphi = (0.25 + 0.75 * outBlend) * dButterflyDphi;
        const double rimScale = c.rimHeightM * f;
        s.h = rimScale * outFactor * invRho3 * taper;
        s.dhdrho = rimScale * (dOutFactorDrho * invRho3 * taper
                             + outFactor * ((-3.0 * invRho3 / rhoEff) * taper + invRho3 * dTaper));
        s.dhdphi = rimScale * dOutFactorDphi * invRho3 * taper;

        // Volume-conserving continuous ejecta balancing apron psi(rho) = rise * taper / rho^2 on [1.0, 3.1].
        const double psiRise = smooth01(1.0, 1.35, rhoEff);
        const double dPsiRise = dSmooth01(1.0, 1.35, rhoEff);
        const double invRho2 = 1.0 / (rhoEff * rhoEff);
        const double psi = psiRise * taper * invRho2;
        const double dPsi = (dPsiRise * taper + psiRise * dTaper) * invRho2 - 2.0 * psi / rhoEff;
        if (psi > 0.0 || dPsi != 0.0) {
            const double hBal = computeOuterBalancingHeight(c, R, f, depth, peakH, ringH, obliq, hasFlightAxis);
            if (hBal != 0.0) {
                s.h += hBal * psi;
                s.dhdrho += hBal * dPsi;
            }
        }
    }
    out.ejecta = std::max(out.ejecta, std::min(1.0, invRho3 * taper * butterfly * c.freshness * reachEnv));
    return s;
}

} // namespace derivean::impacts
