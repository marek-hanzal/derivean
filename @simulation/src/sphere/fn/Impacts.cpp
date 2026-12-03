// Planetary impact scaling and crater response (730 lines). The same material and entry parameters
// drive atmospheric breakup, excavation, thermal response and the continuous crater profile.
// Holsapple (1993) / Melosh (1989) / Grieve & Cintala (1992) crater scaling,
// Schultz & Gault (1990) / Elbeshausen et al. (2013) oblique ellipticity & butterfly ejecta,
// Poncelet (1839) / Allen et al. (1957) / Pierazzo & Melosh (2000) stopping penetration & surviving projectile mass,
// Carslaw & Jaeger (1959) cooling melt heat, and conservative IcoGrid excavation.
#include "sphere/fn/Impacts.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "sphere/constant/Weather.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "ocean/fn/Marine.hpp"
#include "astronomy/constant/Sky.hpp"
#include "isostasy/fn/SurfaceCut.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double kTntJPerKt = 4.184e12;       // J per kiloton TNT
constexpr double kDragCd = 2.0;               // hypersonic blunt-body drag coefficient
constexpr double kSecondsPerYear = astronomy::JulianYear;
constexpr double kRockThermalDiff = mantle::SilicateThermalDiffusivity;
constexpr double kTargetStrengthPa = 5.0e7;   // 50 MPa competent rock Poncelet resistance

double smooth01(double e0, double e1, double x) {
    if (e1 == e0) return x >= e1 ? 1.0 : 0.0;
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

double dSmooth01(double e0, double e1, double x) {
    if (e1 == e0) return 0.0;
    const double t = (x - e0) / (e1 - e0);
    if (t <= 0.0 || t >= 1.0) return 0.0;
    return 6.0 * t * (1.0 - t) / (e1 - e0);
}

geometry::Vec3 projectTangent(geometry::Vec3 v, geometry::Vec3 u) {
    const geometry::Vec3 t = v - u * dot(v, u);
    const double l = length(t);
    return l > 1e-12 ? (t * (1.0 / l)) : geometry::Vec3{};
}

double impactorDensity(impacts::ImpactorKind kind) {
    switch (kind) {
        case impacts::ImpactorKind::Iron:  return 7800.0;
        case impacts::ImpactorKind::Comet: return 1000.0;
        case impacts::ImpactorKind::Stony:
        default:                  return 3000.0;
    }
}

double impactorStrengthPa(impacts::ImpactorKind kind) {
    switch (kind) {
        case impacts::ImpactorKind::Iron:  return 1.0e8;  // 100 MPa metallic iron-nickel
        case impacts::ImpactorKind::Comet: return 1.5e5;  // 0.15 MPa porous icy nucleus
        case impacts::ImpactorKind::Stony:
        default:                  return 3.0e6;  // 3 MPa fractured chondrite
    }
}

} // namespace

ImpactEnvironment sphereImpactEnvironment(const planet::Planet& planet, size_t cell) {
    const double height = ocean::exposedSurfaceAt(planet, cell);
    const size_t n = planet.grid ? size_t(planet.grid->cells) : 0;
    const double mTemp = planet.mantleTemp.size() == n ? double(planet.mantleTemp[cell]) : 0.0;
    const double tempK = std::max(100.0, planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp);
    // Atmospheric mean molar mass from N2 + CO2 + O2 + uncondensed H2O vapour (Pa -> bar).
    constexpr double GasConstant = 8.314462618;
    constexpr double N2BackgroundBar = 0.78;
    const double pTotalBar = std::max(1.0e-6, planet.state.surfacePressurePa * 1.0e-5);
    const double pCo2 = std::max(0.0, planet.state.co2Bar);
    const double pO2 = std::max(0.0, planet.state.oxygenBar);
    const double pN2 = std::min(N2BackgroundBar, std::max(0.0, pTotalBar - pCo2 - pO2));
    const double pH2o = std::max(0.0, pTotalBar - pCo2 - pO2 - pN2);
    const double pSum = std::max(1.0e-9, pN2 + pCo2 + pO2 + pH2o);
    const double molarMass = (pN2 * 0.028013 + pCo2 * 0.044010 + pO2 * 0.031999 + pH2o * 0.018015) / pSum;
    const double scaleHeight = std::clamp((GasConstant * tempK) / (molarMass * physics::Gravity), 1000.0, 60000.0);
    const double pressure = planet.state.surfacePressurePa *
        core::exact::exp((weatherDatum(planet) - height) / scaleHeight);

    // Sample exposed upper-crust rock density (top ~15 km excavation column: sediment / felsic / basalt).
    double rockDensity = 2700.0;
    if (planet.grid && cell < n && planet.crust.felsic.size() == n && planet.crust.basalt.size() == n) {
        const double area = planet.grid->area[cell];
        const double sedM = planet.crust.sediment.size() == n ? isostasy::sedimentVolume(planet, cell) / area : 0.0;
        const double felM = planet.crust.felsic[cell] / area;
        const double basM = planet.crust.basalt[cell] / area;
        constexpr double SampleDepthM = 15'000.0;
        const double useSed = std::min(sedM, SampleDepthM);
        const double useFel = std::min(felM, std::max(0.0, SampleDepthM - useSed));
        const double useBas = std::min(basM, std::max(0.0, SampleDepthM - useSed - useFel));
        const double tot = useSed + useFel + useBas;
        if (tot > 1.0)
            rockDensity = (useSed * petrology::SedimentDensity + useFel * petrology::FelsicDensity + useBas * petrology::BasaltDensity) / tot;
    }
    return {
        .airDensityKgM3 = pressure / (physics::Gravity * scaleHeight),
        .scaleHeightM = scaleHeight,
        .rockDensityKgM3 = rockDensity,
        .gravityMs2 = physics::Gravity,
        .waterDepthM = height - planet.topography.elevation[cell],
    };
}

impacts::CraterScaling computeImpactScaling(
    double diameterM,
    double velocityKmS,
    double angleDeg,
    impacts::ImpactorKind kind,
    ImpactEnvironment environment) {
    impacts::CraterScaling out{};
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

        // Breakup altitude z* where ram pressure rho_air(z*) * v^2 = Y_i (Collins et al. 2005 eq. 10).
        const double pGroundRam = rho0 * v0 * v0;
        if (pGroundRam > yi) {
            const double zStar = scaleHeight * core::exact::log(pGroundRam / yi);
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
    const double vMeltLo = (kind == impacts::ImpactorKind::Iron) ? 3800.0 : (kind == impacts::ImpactorKind::Comet ? 900.0 : 2200.0);
    const double vVapHi  = (kind == impacts::ImpactorKind::Iron) ? 13500.0 : (kind == impacts::ImpactorKind::Comet ? 4200.0 : 9500.0);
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

bool applyCratersToPlanet(planet::Planet& planet) {
    if (!planet.grid || planet.impacts.craters.empty()) return false;
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.crust.felsic.size() != n || planet.crust.basalt.size() != n || planet.crust.sediment.size() != n) return false;
    if (planet.crust.basaltSediment.size() != n) planet.crust.basaltSediment.assign(n, 0.0);
    bool excavatedAny = false;

    struct ImpactExcavationWorkspace {
        std::vector<std::pair<size_t, double>> cavity, collar;
        std::vector<int32_t> queue;
        std::vector<uint32_t> stamp;
        uint32_t epoch{0};
    };
    static thread_local ImpactExcavationWorkspace ws;
    if (ws.stamp.size() != n) {
        ws.stamp.assign(n, 0);
        ws.epoch = 0;
    }

    for (impacts::ImpactCrater& c : planet.impacts.craters) {
        if (c.excavationAttempted || c.excavatedOnGrid) continue;
        c.excavationAttempted = true;
        const double minResolvedRadiusM = std::max(25'000.0, 0.25 * grid.meanSpacing);
        if (c.radiusM < minResolvedRadiusM || c.freshness < 0.12) continue;

        const double R = c.radiusM;
        const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
        const double aSemi = R * std::sqrt(ell);
        const double bSemi = R / std::sqrt(ell);
        const double outerR = std::min({c.ejectaRadiusM, 2.6 * aSemi, std::numbers::pi * geometry::PlanetRadius});
        const double cosOuter = core::exact::cos(std::min(std::numbers::pi, outerR / geometry::PlanetRadius));
        const int32_t seedCell = grid::locateCell(grid, c.unitDir);
        const auto envCenter = sphereImpactEnvironment(planet, size_t(seedCell));
        // Scale transient cavity excavation depth by local Airy rebound factor 1/(1 - rho_c/rho_m)
        // so post-Airy-rebound giant basins match c.depthM instead of rebounding to ~450 m (W4-C3).
        const double airyFactor = 1.0 / (1.0 - std::clamp(envCenter.rockDensityKgM3 / mantle::MantleDensity, 0.5, 0.92));
        const double maxExcDepth = std::min({c.depthM * airyFactor * c.freshness, 0.28 * (2.0 * R), 25'000.0});
        const geometry::Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : geometry::Vec3{};
        const geometry::Vec3 side = length(fwd) > 0.5 ? cross(c.unitDir, fwd) : geometry::Vec3{};
        const double obliq = smooth01(35.0, 10.0, c.impactAngleDeg);

        // Local BFS outward from seedCell visits only cells inside outerR (~10-500 cells)
        // rather than scanning the entire planetary grid per crater.
        ws.cavity.clear();
        ws.collar.clear();
        ws.queue.clear();
        if (++ws.epoch == 0) {
            ws.stamp.assign(n, 0);
            ws.epoch = 1;
        }
        double collarWeightSum = 0.0;
        ws.stamp[size_t(seedCell)] = ws.epoch;
        ws.queue.push_back(seedCell);
        for (size_t head = 0; head < ws.queue.size(); ++head) {
            const size_t i = size_t(ws.queue[head]);
            const double cd = dot(grid.centre[i], c.unitDir);
            if (cd < cosOuter && head > 0) continue;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[i][k];
                if (ws.stamp[size_t(nb)] == ws.epoch) continue;
                if (dot(grid.centre[size_t(nb)], c.unitDir) >= cosOuter) {
                    ws.stamp[size_t(nb)] = ws.epoch;
                    ws.queue.push_back(nb);
                }
            }
            if (cd < cosOuter) continue;
            const double r = core::exact::acos(std::clamp(cd, -1.0, 1.0)) * geometry::PlanetRadius;
            double rho = r / R;
            double azimuthW = 1.0;
            if (length(fwd) > 0.5 && r > 1.0) {
                const geometry::Vec3 radDir = projectTangent(grid.centre[i] - c.unitDir * cd, c.unitDir);
                const double cosPhi = std::clamp(dot(radDir, fwd), -1.0, 1.0);
                const double sinPhi = std::clamp(dot(radDir, side), -1.0, 1.0);
                const double xPar = r * cosPhi;
                const double xPerp = r * sinPhi;
                rho = std::sqrt((xPar / aSemi) * (xPar / aSemi) + (xPerp / bSemi) * (xPerp / bSemi));
                // Oblique butterfly ejecta redistribution on macro IcoGrid (Schultz & Gault 1990).
                azimuthW = std::max(0.15, 1.0 + obliq * (0.45 * (sinPhi * sinPhi - 0.5) + 0.35 * cosPhi
                                                         - 0.55 * smooth01(-0.35, -0.95, cosPhi)));
            }

            if (rho < 0.88) {
                const double bowlFrac = 1.0 - (rho / 0.88) * (rho / 0.88);
                ws.cavity.emplace_back(i, bowlFrac);
            } else if (r <= outerR) {
                // Housen et al. (1983) / Schultz & Gault (1990) asymmetric ejecta blanket weight ~ azimuthW * rho^-3 * area.
                const double w = grid.area[i] * azimuthW / core::exact::pow(std::max(0.90, rho), 3.0);
                ws.collar.emplace_back(i, w);
                collarWeightSum += w;
            }
        }

        if (collarWeightSum <= 0.0 || ws.cavity.empty()) continue;

        double totalFelsicExc = 0.0;
        double totalBasaltExc = 0.0;
        double totalMeltMoved = 0.0;
        double releasedWater = 0.0;
        const bool emplaceMelt = c.meltThicknessM > 0.0 && c.energyJoules > 0.0;
        if (emplaceMelt && planet.crust.magmaticCrust.size() != n) planet.crust.magmaticCrust.resize(n);
        // Whole-lithosphere shock-fracture damage scales with fracture penetration depth (~0.40 * R)
        // relative to local lithospheric thickness and basin-forming impact energy >= 1e22 J
        // (Melosh 1989; O'Neill et al. 2017, credits/planet.md), so moderate craters do not
        // punch uncoupled holes through mature plates while giant basins still nucleate weak zones.
        const bool damageLithosphere = c.energyJoules >= 1.0e22 && planet.tectonics.damage.size() == n;
        const double impactDamageScale = damageLithosphere
            ? (0.25 + 0.75 * std::clamp((core::exact::log10(c.energyJoules) - 22.0) / 2.0, 0.0, 1.0))
            : 0.0;
        const bool hasMantleTemp = planet.mantleTemp.size() == n;
        for (const auto& [i, bowlFrac] : ws.cavity) {
            double rockVolume = maxExcDepth * bowlFrac * grid.area[i];
            if (!planet.crust.magmaticCrust.empty()) {
                const auto& magma = planet.crust.magmaticCrust[i];
                rockVolume = std::max(0.0, rockVolume - magma.lava.volume);
                // The excavation solver transports solid sediment. It stops
                // at an intrusion instead of taking the residue under it.
                if (magma.intrusion.volume + magma.felsic.volume > 0.0)
                    rockVolume = std::min(rockVolume, isostasy::sedimentVolume(planet, i) + planet.crust.felsic[i] + planet.crust.basalt[i]);
            }
            const auto cut = isostasy::cutSurface(planet, i, rockVolume);
            double ejectFelsic = cut.felsic;
            double ejectBasalt = cut.basalt;
            // Authoritative impact melt sheet emplacement into magmaticCrust (Grieve & Cintala 1992):
            // enthalpy is referenced to localSurface matching SphereHeatPipes.cpp.
            if (emplaceMelt && (ejectFelsic + ejectBasalt) > 0.0) {
                const double meltTarget = std::min(ejectFelsic + ejectBasalt, c.meltThicknessM * bowlFrac * grid.area[i]);
                const double meltShare = meltTarget / (ejectFelsic + ejectBasalt);
                const double meltBasalt = ejectBasalt * meltShare;
                const double meltFelsic = ejectFelsic * meltShare;
                ejectBasalt -= meltBasalt;
                ejectFelsic -= meltFelsic;
                totalMeltMoved += meltBasalt + meltFelsic;
                constexpr double ImpactSuperheatK = 200.0;
                constexpr double FelsicSolidusK = 1050.0;
                const double localSurface = planet.climate.surfaceKelvin
                    + (hasMantleTemp ? planet.state.surfaceThermalResponse * double(planet.mantleTemp[i]) : 0.0);
                const double basaltEnthalpy = mantle::SilicateFusionJkg
                    + mantle::SilicateHeatCapacity * (std::max(0.0, mantle::PrimordialSolidusK - localSurface) + ImpactSuperheatK);
                const double felsicEnthalpy = mantle::SilicateFusionJkg
                    + mantle::SilicateHeatCapacity * (std::max(0.0, FelsicSolidusK - localSurface) + ImpactSuperheatK);
                planet.crust.magmaticCrust[i].lava.volume += meltBasalt;
                planet.crust.magmaticCrust[i].lava.enthalpy += meltBasalt * petrology::BasaltDensity * basaltEnthalpy;
                planet.crust.magmaticCrust[i].felsic.volume += meltFelsic;
                planet.crust.magmaticCrust[i].felsic.enthalpy += meltFelsic * petrology::FelsicDensity * felsicEnthalpy;
            }
            if (damageLithosphere) {
                const double lidM = std::max(10'000.0,
                    planet.lid.solidLid.empty() ? planet.state.lithosphereM : double(planet.lid.solidLid[i]));
                const double penFrac = std::clamp((0.40 * R * bowlFrac) / lidM, 0.0, 1.0);
                const float dmg = float(std::clamp(0.85 * penFrac * impactDamageScale, 0.0, 0.85));
                planet.tectonics.damage[i] = std::max(planet.tectonics.damage[i], dmg);
            }
            totalFelsicExc += ejectFelsic;
            totalBasaltExc += ejectBasalt;
            releasedWater += cut.water;
            ocean::placeSurfaceWater(planet, i, cut.water);
        }
        releaseBoundWater(planet, releasedWater, CrustWaterDestination::Surface);
        // Giant impact ocean vaporization (Sleep et al. 1989; Zahnle & Sleep 2006):
        // ~15% of impact kinetic energy flash-boils ocean water into atmospheric vapor,
        // conserving total planetary water inventory identically and updating surface pressure.
        double boiled = 0.0;
        if (c.energyJoules >= 1.0e22 && planet.ocean.surfaceWater > 0.0 && planet.ocean.marineCellM3.size() == n) {
            constexpr double OceanHeatCoupling = 0.15;
            constexpr double LiquidWaterHeatCapacityJkgK = 4184.0;
            constexpr double WaterVaporizationJkg = 2.257e6;
            const double dT = std::max(0.0, planet.state.boilingKelvin - planet.climate.surfaceKelvin);
            const double jPerM3 = physics::LiquidEquivalentDensity * (LiquidWaterHeatCapacityJkgK * dT + WaterVaporizationJkg);
            double remainingBoil = std::min(planet.ocean.surfaceWater, (OceanHeatCoupling * c.energyJoules) / jPerM3);
            for (const auto& [i, bowlFrac] : ws.cavity) {
                if (remainingBoil <= 0.0) break;
                const double take = std::min(planet.ocean.marineCellM3[i], remainingBoil);
                planet.ocean.marineCellM3[i] -= take;
                remainingBoil -= take;
                boiled += take;
            }
            for (const auto& [idx, weight] : ws.collar) {
                if (remainingBoil <= 0.0) break;
                const double take = std::min(planet.ocean.marineCellM3[idx], remainingBoil);
                planet.ocean.marineCellM3[idx] -= take;
                remainingBoil -= take;
                boiled += take;
            }
            if (boiled > 0.0) {
                planet.ocean.surfaceWater = std::max(0.0, planet.ocean.surfaceWater - boiled);
                updateSurfaceBoilingPoint(planet);
            }
        }
        if (totalFelsicExc == 0.0 && totalBasaltExc == 0.0 && totalMeltMoved == 0.0 && boiled == 0.0) continue;
        if (totalFelsicExc > 0.0 || totalBasaltExc > 0.0) {
            for (const auto& [idx, weight] : ws.collar) {
                const double share = weight / collarWeightSum;
                planet.crust.sediment[idx] += totalFelsicExc * share;
                planet.crust.basaltSediment[idx] += totalBasaltExc * share;
            }
        }
        c.excavatedOnGrid = true;
        excavatedAny = true;
    }
    return excavatedAny;
}

impacts::ImpactRelief evaluateImpactRelief(const std::vector<impacts::ImpactCrater>& craters, geometry::Vec3 unitDir,
                                  double filterMeters, double planetAgeYears) {
    impacts::ImpactRelief out{};
    if (craters.empty()) return out;
    const geometry::Vec3 u = normalized(unitDir);
    double bestScore = 0.0;

    for (const impacts::ImpactCrater& c : craters) {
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

        // For giant craters already excavated onto IcoGrid, omit the macro bowl depression and
        // macro ejecta blanket (both are already conservatively represented on the L5 mesh)
        // and apply only strictly zero-net-volume sub-cell detail (terraced inner wall,
        // central peak, peak ring). For sub-L5 craters, add a smooth continuous ejecta
        // balancing apron on rho in [1, 3.1] so every crater has exact zero net displaced
        // volume (zero rock creation and zero off-ledger water creation at fixed sea level).
        constexpr double TerrMeanBias = -0.14609186220737017;
        constexpr double ComplexWallCavInt = 0.33165999916666561;
        constexpr double CentralPeakInt = 0.0097999714936583583;
        constexpr double PeakRingInt = 0.072316073755222282;
        constexpr double ExcPeakBeta = 0.27400460794354503;
        constexpr double ExcRingBeta = 0.52126484957024877;

        const double f = c.freshness * mip;
        const bool excavated = c.excavatedOnGrid;
        const double depth = excavated ? 0.0 : (c.depthM * f);
        const double terrDepth = c.depthM * f;
        const double rimH = excavated ? 0.0 : (c.rimHeightM * f * (0.75 + 0.25 * butterfly));
        const double dRimDphi = excavated ? 0.0 : (c.rimHeightM * f * 0.25 * dButterflyDphi);
        const double peakH = c.centralPeakM * f;
        const double ringH = c.peakRingM * f;

        double h = 0.0;
        double dhdrho = 0.0;
        double dhdphi = 0.0;

        if (rhoEff < 1.0) {
            const bool complex = (2.0 * R) >= 3200.0;
            if (!complex) {
                if (!excavated) {
                    // Simple bowl crater: smooth parabolic cavity rising to asymmetric rimH at rho = 1.
                    const double t = rhoEff * rhoEff;
                    h = -depth * (1.0 - t) + rimH * t * t;
                    dhdrho = 2.0 * depth * rhoEff + 4.0 * rimH * t * rhoEff;
                    dhdphi = dRimDphi * t * t;
                }
            } else {
                // Complex terraced crater: flat melt-sheet floor, steep slumped inner wall, raised rim.
                if (!excavated) {
                    const double wallT = smooth01(0.62, 1.0, rhoEff);
                    const double dWall = dSmooth01(0.62, 1.0, rhoEff);
                    h = -depth * (1.0 - wallT) + rimH * wallT;
                    dhdrho = (depth + rimH) * dWall;
                    dhdphi = dRimDphi * wallT;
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
                h += terrace * terrEnv;
                dhdrho += dTerrace * terrEnv + terrace * dTerrEnv;

                // Central rebound peak inside rho < 0.50 (zero-mean DoG when already excavated on L5).
                if (peakH > 1.0 && rhoEff < 0.50) {
                    const double s = rhoEff / 0.14;
                    const double e1 = core::exact::exp(-s * s);
                    if (!excavated) {
                        h += peakH * e1;
                        dhdrho += peakH * e1 * (-2.0 * s / 0.14);
                    } else {
                        const double e2 = core::exact::exp(-0.25 * s * s);
                        const double cut = 1.0 - smooth01(0.38, 0.50, rhoEff);
                        const double dCut = -dSmooth01(0.38, 0.50, rhoEff);
                        const double invNorm = 1.0 / (1.0 - ExcPeakBeta);
                        const double gVal = (e1 - ExcPeakBeta * e2) * invNorm;
                        const double dGDrho = (e1 * (-2.0 * s) - ExcPeakBeta * e2 * (-0.5 * s)) * (invNorm / 0.14);
                        h += peakH * gVal * cut;
                        dhdrho += peakH * (dGDrho * cut + gVal * dCut);
                    }
                }
                // Inner peak-ring ridge at rho ~ 0.48 for multi-ring basins (D >= 25 km).
                if (ringH > 1.0 && rhoEff > 0.18 && rhoEff < 0.78) {
                    const double s = (rhoEff - 0.48) / 0.085;
                    const double e1 = core::exact::exp(-s * s);
                    if (!excavated) {
                        h += ringH * e1;
                        dhdrho += ringH * e1 * (-2.0 * s / 0.085);
                    } else {
                        const double e2 = core::exact::exp(-0.25 * s * s);
                        const double rRise = smooth01(0.18, 0.28, rhoEff);
                        const double dRRise = dSmooth01(0.18, 0.28, rhoEff);
                        const double rFall = 1.0 - smooth01(0.68, 0.78, rhoEff);
                        const double dRFall = -dSmooth01(0.68, 0.78, rhoEff);
                        const double cut = rRise * rFall;
                        const double dCut = dRRise * rFall + rRise * dRFall;
                        const double invNorm = 1.0 / (1.0 - ExcRingBeta);
                        const double gVal = (e1 - ExcRingBeta * e2) * invNorm;
                        const double dGDrho = (e1 * (-2.0 * s) - ExcRingBeta * e2 * (-0.5 * s)) * (invNorm / 0.085);
                        h += ringH * gVal * cut;
                        dhdrho += ringH * (dGDrho * cut + gVal * dCut);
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
        } else {
            // Raised structural rim decaying smoothly into Housen et al. (1983) / Schultz & Gault (1990) butterfly ejecta.
            // Smoothly blend inner rim factor (0.75 + 0.25 * butterfly) -> full butterfly over rhoEff in [1.0, 1.45]
            // so height and azimuthal gradient are strictly C^0-continuous across the crater rim (rhoEff == 1.0).
            const double taper = 1.0 - smooth01(2.2, 3.1, rhoEff);
            const double dTaper = -dSmooth01(2.2, 3.1, rhoEff);
            const double invRho3 = 1.0 / (rhoEff * rhoEff * rhoEff);
            if (!excavated) {
                const double outBlend = smooth01(1.0, 1.45, rhoEff);
                const double dOutBlend = dSmooth01(1.0, 1.45, rhoEff);
                const double rimFactor = 0.75 + 0.25 * butterfly;
                const double outFactor = rimFactor + outBlend * 0.75 * (butterfly - 1.0);
                const double dOutFactorDrho = dOutBlend * 0.75 * (butterfly - 1.0);
                const double dOutFactorDphi = (0.25 + 0.75 * outBlend) * dButterflyDphi;
                const double rimScale = c.rimHeightM * f;
                h = rimScale * outFactor * invRho3 * taper;
                dhdrho = rimScale * (dOutFactorDrho * invRho3 * taper
                                     + outFactor * ((-3.0 * invRho3 / rhoEff) * taper + invRho3 * dTaper));
                dhdphi = rimScale * dOutFactorDphi * invRho3 * taper;

                // Volume-conserving continuous ejecta balancing apron psi(rho) = rise * taper / rho^2
                // on [1.0, 3.1]: decays smoothly outward like distal ejecta, vanishes with zero slope
                // at rho = 1.0 and rho = 3.1 so rim crest continuity is exact while total displaced
                // volume integral over the crater footprint equals zero.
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
                    double iIn = 0.0;
                    if (!complex) {
                        iIn = -0.25 * depth + (1.0 / 6.0) * rimScale * meanRimFactor;
                    } else {
                        iIn = -ComplexWallCavInt * depth + (0.5 - ComplexWallCavInt) * rimScale * meanRimFactor
                            + (peakH > 1.0 ? CentralPeakInt * peakH : 0.0)
                            + (ringH > 1.0 ? PeakRingInt * ringH : 0.0);
                    }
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
                        h += hBal * psi;
                        dhdrho += hBal * dPsi;
                    }
                }
            }
            out.ejecta = std::max(out.ejecta, std::min(1.0, invRho3 * taper * butterfly * c.freshness * reachEnv));
        }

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

        out.offset += hEnv;
        out.grad = out.grad + totalGrad;

        const double score = (rho < 1.0 ? 2.0 : 1.0) * (1.0 - std::min(1.0, rho / 3.1)) * c.freshness;
        if (score > bestScore) {
            bestScore = score;
            out.dominant = &c;
        }
    }
    return out;
}

impacts::ImpactSummary summarizeImpacts(const planet::Planet& planet, const std::vector<impacts::ImpactEvent>& events, geometry::Vec3 unitDir) {
    impacts::ImpactSummary sum{};
    sum.preservedCraters = int(planet.impacts.craters.size());
    sum.activeBolides = int(events.size());
    const geometry::Vec3 u = normalized(unitDir);
    for (const impacts::ImpactCrater& c : planet.impacts.craters) {
        const double cd = std::clamp(dot(u, c.unitDir), -1.0, 1.0);
        const double r = core::exact::acos(cd) * geometry::PlanetRadius;
        const double distKm = r * 0.001;
        if (distKm < sum.nearestCraterKm) {
            sum.nearestCraterKm = distKm;
            sum.nearestCraterDiamKm = (2.0 * c.radiusM) * 0.001;
            sum.nearestCraterAgeMyr = std::max(0.0, planet.time - c.formedAtYears) * 1.0e-6;
            sum.nearestCraterFreshness = c.freshness;
            sum.nearestCraterAngleDeg = c.impactAngleDeg;
            sum.nearestCraterEllipticity = c.ellipticity;
            double rhoEll = c.radiusM > 1.0 ? (r / c.radiusM) : 1e9;
            const geometry::Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : geometry::Vec3{};
            if (c.radiusM > 1.0 && length(fwd) > 0.5 && r > 1.0) {
                const geometry::Vec3 side = cross(c.unitDir, fwd);
                const geometry::Vec3 radDir = projectTangent(u - c.unitDir * cd, c.unitDir);
                const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
                const double aSemi = c.radiusM * std::sqrt(ell);
                const double bSemi = c.radiusM / std::sqrt(ell);
                const double xPar = r * dot(radDir, fwd);
                const double xPerp = r * dot(radDir, side);
                rhoEll = std::sqrt((xPar / aSemi) * (xPar / aSemi) + (xPerp / bSemi) * (xPerp / bSemi));
            }
            sum.insideCrater = rhoEll <= 1.15;
        }
    }
    return sum;
}

} // namespace derivean::sim
