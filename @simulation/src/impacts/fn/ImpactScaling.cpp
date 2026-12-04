#include "impacts/fn/Impacts.hpp"
#include "impacts/fn/ImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::impacts {
namespace {

constexpr double kTntJPerKt = 4.184e12;     // J per kiloton TNT
constexpr double kDragCd = 2.0;             // hypersonic blunt-body drag coefficient
constexpr double kTargetStrengthPa = 5.0e7; // 50 MPa competent rock Poncelet resistance

double impactorDensity(ImpactorKind kind) {
    switch (kind) {
        case ImpactorKind::Iron:  return 7800.0;
        case ImpactorKind::Comet: return 1000.0;
        case ImpactorKind::Stony:
        default:                  return 3000.0;
    }
}

double impactorStrengthPa(ImpactorKind kind) {
    switch (kind) {
        case ImpactorKind::Iron:  return 1.0e8; // 100 MPa metallic iron-nickel
        case ImpactorKind::Comet: return 1.5e5; // 0.15 MPa porous icy nucleus
        case ImpactorKind::Stony:
        default:                  return 3.0e6; // 3 MPa fractured chondrite
    }
}

} // namespace

CraterScaling computeImpactScaling(
    double diameterM,
    double velocityKmS,
    double angleDeg,
    ImpactorKind kind,
    ImpactEnvironment environment) {
    CraterScaling out{};
    if (!std::isfinite(diameterM) || !std::isfinite(velocityKmS) || diameterM <= 0.05 || velocityKmS <= 0.5) {
        return out;
    }

    const double L = diameterM;
    const double v0 = std::clamp(velocityKmS, 1.0, 75.0) * 1000.0;
    const double clampedAngle = std::clamp(angleDeg, 5.0, 90.0);
    const double thetaRad = clampedAngle * (std::numbers::pi / 180.0);
    const double sinTheta = std::max(0.087, core::exact::sin(thetaRad));
    const double cosTheta = std::max(0.0, core::exact::cos(thetaRad));
    const double rhoI = impactorDensity(kind);
    const double rhoT = std::max(500.0, environment.rockDensityKgM3);
    const double g = std::max(0.5, environment.gravityMs2);

    const double mass = (std::numbers::pi / 6.0) * rhoI * L * L * L;
    out.impactorMassKg = mass;
    out.angleDeg = clampedAngle;
    out.energyJoules = 0.5 * mass * v0 * v0;
    out.tntKilotons = out.energyJoules / kTntJPerKt;
    // Collins et al. (2005) eq. 32 thermal fireball radius & luminous efficiency (eta ~ 3e-3).
    out.fireballRadiusM = 0.002 * core::exact::cbrt(out.energyJoules);
    out.peakThermalJ = 3.0e-3 * out.energyJoules;

    // 1. Atmospheric entry, aerodynamic ram-pressure breakup & pancake airburst (Chyba et al. 1993; Collins et al. 2005).
    double vSurf = v0;
    if (environment.airDensityKgM3 > 1e-4) {
        const double rho0 = environment.airDensityKgM3;
        const double scaleHeight = environment.scaleHeightM;
        const double yi = impactorStrengthPa(kind);
        // Atmospheric deceleration prior to breakup (exponential slab column).
        const double dragParam = (0.75 * kDragCd * rho0 * scaleHeight) / (rhoI * L * sinTheta);
        const double vGroundIntact = v0 * core::exact::exp(-std::min(12.0, dragParam));

        // Collins, Melosh & Marcus (2005) Eqs. 9-11: breakup occurs only if I_f < 1, with
        // pre-breakup atmospheric deceleration accounted for in z*.
        const double pGroundRam = rho0 * v0 * v0;
        const double ifParam = (4.07 * kDragCd * scaleHeight * yi) / (rhoI * L * v0 * v0 * sinTheta);
        const double zStar = (ifParam < 1.0 && pGroundRam > yi)
            ? -scaleHeight * (core::exact::log(yi / pGroundRam)
                + 1.308 - 0.314 * ifParam - 1.303 * std::sqrt(1.0 - ifParam))
            : -1.0;
        if (zStar > 0.0) {
            const double rhoStar = rho0 * core::exact::exp(-zStar / scaleHeight);
            // Pancake dispersion scale height l_disp (Chyba et al. 1993; Collins et al. 2005 eq. 12).
            const double dispScale = L * sinTheta * std::sqrt(rhoI / std::max(1e-6, kDragCd * rhoStar));
            const double fpRatio = 7.0; // pancake factor ~7 before catastrophic energy deposition
            const double burstDrop = 2.0 * scaleHeight * core::exact::log1p(
                dispScale / (2.0 * scaleHeight) * std::sqrt(fpRatio * fpRatio - 1.0));
            const double zBurst = zStar - burstDrop;
            if (zBurst > 0.0) {
                out.airburst = true;
                out.airburstAltM = std::clamp(zBurst, 250.0, 65000.0);
                out.surfaceVelocityMs = 0.0;
                // Vaporized/ablated meteorite smoke cloud enters high atmosphere (Toon et al. 1997).
                out.ejectaDustKg = 0.35 * mass;
                return out;
            }
            // Survived breakup to reach ground: Collins et al. (2005) Eq. 17 pancake atmospheric
            // deceleration integrating L(z)^2 * rho(z) from breakup altitude z* to surface.
            const double vStar = v0 * core::exact::exp(-std::min(12.0, (0.75 * kDragCd * rhoStar * scaleHeight) / (rhoI * L * sinTheta)));
            const double halfArg = std::min(12.0, zStar / (2.0 * scaleHeight));
            const double e = core::exact::expm1(halfArg);
            const double gamma = (2.0 * scaleHeight) / std::max(1.0, dispScale);
            const double pancakeIntegral = scaleHeight * (core::exact::expm1(2.0 * halfArg)
                + 2.0 * gamma * gamma * e * e * e * (1.0 / 3.0 + 0.25 * e));
            const double pancakeDrag = (0.75 * kDragCd * rhoStar * pancakeIntegral) / (rhoI * L * sinTheta);
            vSurf = std::min(vGroundIntact, vStar * core::exact::exp(-std::min(12.0, pancakeDrag)));
        } else {
            vSurf = vGroundIntact;
        }
    }

    if (vSurf < 250.0) {
        out.airburst = true;
        out.airburstAltM = 2500.0;
        out.ejectaDustKg = 0.25 * mass;
        return out;
    }
    out.surfaceVelocityMs = vSurf;

    // 2. Holsapple (1993) / Collins et al. (2005) gravity-regime transient cavity diameter (competent rock).
    const double sizeFactor = core::exact::pow(L, 0.78) * core::exact::pow(g, -0.22) * core::exact::cbrt(sinTheta);
    double vRock = vSurf;
    if (environment.waterDepthM > 0.0) {
        // Rigid-projectile drag in water, Wünnemann et al. (2010), eqs. 1–2.
        // Estimate the water cavity from the energy coupled into that layer
        // using the water-target scaling in Collins et al. (2005).
        constexpr double waterDrag = 0.877;
        const double drag = (0.75 * waterDrag * physics::LiquidEquivalentDensity * environment.waterDepthM)
                          / (rhoI * L * sinTheta);
        const double waterFraction = -core::exact::expm1(-2.0 * drag);
        vRock *= core::exact::exp(-drag);
        out.rockVelocityMs = vRock;
        out.waterEnergyJoules = 0.5 * mass * vSurf * vSurf * waterFraction;
        const double waterVelocity = vSurf * std::sqrt(waterFraction);
        out.waterCavityM = 1.365 * sizeFactor * core::exact::cbrt(rhoI / physics::LiquidEquivalentDensity)
                         * core::exact::pow(waterVelocity, 0.44);
        // Separate penetration from shock transfer through the water. A
        // projectile below the basement strength cannot open a cavity here.
        if (rhoI * vRock * vRock < kTargetStrengthPa) return out;
    }
    out.rockVelocityMs = vRock;
    const double dtc = 1.161 * sizeFactor * core::exact::cbrt(rhoI / rhoT) * core::exact::pow(vRock, 0.44);
    out.transientDiameterM = dtc;

    // 3. Oblique ellipticity (Schultz & Gault 1990; Elbeshausen et al. 2013): circular for theta >= 15 deg,
    //    elongating smoothly downrange up to a/b ~ 2.2 at grazing 5 deg impacts.
    out.ellipticity = 1.0 + 1.2 * smooth01(15.0, 5.0, clampedAngle);

    // 4. Projectile penetration, oblique gouge & surviving arrested mass
    //    (Poncelet 1839; Allen, Mayfield & Morrison 1957; Melosh 1989; Pierazzo & Melosh 2000).
    //    Integrating m v dv/dx = -R_t A - (1/2) C_d rho_t A v^2 yields d = (m / (C_d rho_t A)) * ln(1 + C_d rho_t v^2 / (2 R_t)).
    const double area = 0.25 * std::numbers::pi * L * L;
    constexpr double kRockCd = 1.0;
    const double ponceletPath = (mass / std::max(1.0, kRockCd * rhoT * area))
                              * core::exact::log1p((kRockCd * rhoT * vRock * vRock) / (2.0 * kTargetStrengthPa));
    const double hydroDepth = L * std::sqrt(rhoI / rhoT);
    const double hyperBlend = smooth01(2500.0, 7500.0, vRock);
    const double pathM = ponceletPath * (1.0 - hyperBlend) + hydroDepth * hyperBlend;
    out.penetrationDepthM = std::clamp(pathM * sinTheta, 0.2 * L, std::max(2.0 * L, 0.45 * dtc));
    const double gougeAngleW = smooth01(45.0, 25.0, clampedAngle);
    out.gougeLengthM = gougeAngleW > 0.0
        ? std::clamp((pathM * cosTheta + (out.ellipticity - 1.0) * dtc * 0.55) * gougeAngleW, 0.0, 2.5 * dtc)
        : 0.0;

    // Normal shock velocity v_n = v_surf * sin(theta) controls projectile shock vaporization (Pierazzo & Melosh 2000).
    const double vNormal = vRock * sinTheta;
    const double vMeltLo = (kind == ImpactorKind::Iron) ? 3800.0 : (kind == ImpactorKind::Comet ? 900.0 : 2200.0);
    const double vVapHi  = (kind == ImpactorKind::Iron) ? 13500.0 : (kind == ImpactorKind::Comet ? 4200.0 : 9500.0);
    const double surviveFrac = std::clamp((1.0 - smooth01(vMeltLo, vVapHi, vNormal)) * (0.85 + 0.15 * (1.0 - sinTheta)), 0.0, 0.95);
    out.survivingMassKg = mass * surviveFrac;

    // 5. Simple-to-complex transition on Earth-gravity rock (Melosh 1989; Grieve & Pesonen 1992): D_c ~ 3.2 km.
    const double dc = 3200.0 * (9.81 / g);
    const bool complex = (1.25 * dtc) >= dc;
    if (!complex) {
        out.finalDiameterM = 1.25 * dtc;
        out.depthM = 0.20 * out.finalDiameterM;
        out.rimHeightM = 0.036 * out.finalDiameterM;
        out.centralPeakM = 0.0;
        out.peakRingM = 0.0;
    } else {
        out.finalDiameterM = 1.17 * core::exact::pow(dtc, 1.13) * core::exact::pow(dc, -0.13);
        const double dKm = out.finalDiameterM * 0.001;
        // Complex crater depth d_fr (km) = 0.40 * D_km^0.30 (Melosh 1989 / Grieve & Pesonen 1992).
        out.depthM = std::min(out.finalDiameterM * 0.16, 400.0 * core::exact::pow(std::max(dKm, 0.1), 0.30));
        out.rimHeightM = std::clamp(0.022 * out.finalDiameterM * core::exact::pow(std::max(1.0, dKm / 3.2), -0.35), 40.0, 2600.0);
        if (out.finalDiameterM < 25000.0) {
            out.centralPeakM = std::clamp(out.depthM * 0.34 * smooth01(dc, dc * 2.5, out.finalDiameterM), 0.0, out.depthM * 0.45);
        } else {
            // Peak-ring & multi-ring impact basins (D >= 25 km, e.g. Chicxulub, Manicouagan, Sudbury).
            out.centralPeakM = out.depthM * 0.14;
            out.peakRingM = std::clamp(out.depthM * 0.32, 80.0, 1400.0);
        }
    }

    const double R = 0.5 * out.finalDiameterM;
    const double aSemi = R * std::sqrt(out.ellipticity);
    // Housen et al. (1983) / Melosh (1989) continuous ejecta blanket reach (~3.1 * aSemi),
    // bounded physically by the planetary antipode pi * R_p so lo <= hi always holds even
    // for giant Late Veneer basin-forming impacts (R >= 1,400 km).
    constexpr double MaxSphericalReachM = std::numbers::pi * geometry::PlanetRadius;
    const double minReachM = std::min(aSemi + 500.0, MaxSphericalReachM);
    out.ejectaRadiusM = std::clamp(aSemi * 3.1, minReachM, MaxSphericalReachM);
    // Impact melt sheet thickness proxy (Grieve & Cintala 1992): scales super-linearly with diameter above ~5 km.
    out.meltThicknessM = complex ? std::clamp(0.015 * out.finalDiameterM * smooth01(3200.0, 20000.0, out.finalDiameterM), 0.0, 1800.0) : 0.0;

    // Fine wind-transported sub-10 um ejecta dust + vaporized projectile condensate (Toon et al. 1997):
    // transient cavity excavated volume V_tc ~ (pi / 32) * D_tc^3; ~8e-4 fine aerosol mass fraction.
    const double excavatedMassKg = rhoT * (std::numbers::pi / 32.0) * dtc * dtc * dtc;
    const double vaporizedProjKg = std::max(0.0, mass - out.survivingMassKg);
    out.ejectaDustKg = 8.0e-4 * excavatedMassKg + 0.30 * vaporizedProjKg;
    return out;
}

} // namespace derivean::impacts
