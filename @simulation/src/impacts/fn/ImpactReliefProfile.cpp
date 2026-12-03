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

// Volume-conserving constants for sub-cell crater relief and zero-mean DoG features.
constexpr double TerrMeanBias = -0.14609186220737017;
constexpr double ComplexWallCavInt = 0.33165999916666561;
constexpr double CentralPeakInt = 0.0097999714936583583;
constexpr double PeakRingInt = 0.072316073755222282;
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
    double butterfly, double dButterflyDphi, double reachEnv,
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
            const bool complex = (2.0 * R) >= 3200.0;
            double meanB = 1.0;
            if (obliq > 1e-4) {
                constexpr int NAz = 12;
                double bSum = 0.0;
                for (int k = 0; k < NAz; ++k) {
                    const double a = (double(k) + 0.5) * (2.0 * std::numbers::pi / double(NAz));
                    const double cA = core::exact::cos(a);
                    const double sA = core::exact::sin(a);
                    const double rb = 1.0 + obliq * (0.45 * (sA * sA - 0.5) + 0.35 * cA
                                                     - 0.55 * smooth01(-0.35, -0.95, cA));
                    bSum += std::max(0.12, rb);
                }
                meanB = bSum / double(NAz);
            }
            const double meanRimFactor = 0.75 + 0.25 * meanB;
            const double iIn = !complex
                ? (-0.25 * depth + (1.0 / 6.0) * rimScale * meanRimFactor)
                : (-ComplexWallCavInt * depth + (0.5 - ComplexWallCavInt) * rimScale * meanRimFactor
                   + (peakH > 1.0 ? CentralPeakInt * peakH : 0.0)
                   + (ringH > 1.0 ? PeakRingInt * ringH : 0.0));
            // Piecewise 4-point Gauss-Legendre quadrature across smooth01 knots on [1.0, rMax].
            const double reachRatio = c.ejectaRadiusM / R;
            const double rMax = std::min(3.1, 0.99 * reachRatio);
            double kEj = 0.0;
            double kPsi = 0.0;
            if (rMax > 1.0) {
                double knots[6];
                int nKnots = 0;
                knots[nKnots++] = 1.0;
                for (double kVal : {1.35, 1.45, 2.2, 0.82 * reachRatio}) {
                    if (kVal > 1.0 + 1e-9 && kVal < rMax - 1e-9) knots[nKnots++] = kVal;
                }
                knots[nKnots++] = rMax;
                std::sort(knots, knots + nKnots);
                static constexpr double GlX[4] = {
                    -0.86113631159405257, -0.33998104358485626,
                     0.33998104358485626,  0.86113631159405257
                };
                static constexpr double GlW[4] = {
                     0.34785484513745386,  0.65214515486254614,
                     0.65214515486254614,  0.34785484513745386
                };
                for (int seg = 0; seg + 1 < nKnots; ++seg) {
                    const double a = knots[seg];
                    const double b = knots[seg + 1];
                    if (b - a <= 1e-12) continue;
                    const double mid = 0.5 * (a + b);
                    const double half = 0.5 * (b - a);
                    for (int q = 0; q < 4; ++q) {
                        const double rq = mid + half * GlX[q];
                        const double wq = half * GlW[q];
                        const double reQ = 1.0 - smooth01(0.82 * reachRatio, 0.99 * reachRatio, rq);
                        const double tapQ = 1.0 - smooth01(2.2, 3.1, rq);
                        const double obQ = smooth01(1.0, 1.45, rq);
                        const double ofQ = meanRimFactor + obQ * 0.75 * (meanB - 1.0);
                        kEj += wq * ofQ * (1.0 / (rq * rq)) * tapQ * reQ;
                        kPsi += wq * smooth01(1.0, 1.35, rq) * tapQ * reQ / rq;
                    }
                }
            }
            if (kPsi > 1e-9) {
                const double hBal = -(iIn + rimScale * kEj) / kPsi;
                s.h += hBal * psi;
                s.dhdrho += hBal * dPsi;
            }
        }
    }
    out.ejecta = std::max(out.ejecta, std::min(1.0, invRho3 * taper * butterfly * c.freshness * reachEnv));
    return s;
}

} // namespace derivean::impacts
