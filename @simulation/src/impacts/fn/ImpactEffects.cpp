#include "impacts/fn/ImpactTransport.hpp"
#include "impacts/fn/ImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::impacts {
namespace {

constexpr double kSoundMs = 340.0;
constexpr double kMaxVisibleKm = 1200.0;
constexpr double kMaxAirDustKgM3 = 5.0e-4;
constexpr double kDustScaleHeightM = 3000.0;

} // namespace

ImpactLocalEffect impactEffectAt(const std::vector<ImpactEvent>& events, geometry::Vec3 observerUnitDir,
                                 double calendarSeconds, geometry::Vec3 localWindEcef, double observerAltitudeM) {
    ImpactLocalEffect out{};
    if (events.empty() || !std::isfinite(calendarSeconds)) return out;
    const geometry::Vec3 u = normalized(observerUnitDir);
    const double observerRadius = geometry::PlanetRadius + observerAltitudeM;
    const geometry::Vec3 observer = u * observerRadius;

    // Local geographic East / North tangent basis at observer; project ECEF wind directly so drift stays
    // invariant across polar parallel-transport anchor rotations.
    geometry::Vec3 obsEast = projectTangent({-u.y, u.x, 0.0}, u);
    if (length(obsEast) < 0.5) obsEast = {1.0, 0.0, 0.0};
    const geometry::Vec3 obsNorth = normalized(cross(u, obsEast));
    const geometry::Vec3 windTan = (std::isfinite(localWindEcef.x) && std::isfinite(localWindEcef.y) && std::isfinite(localWindEcef.z))
        ? (localWindEcef - u * dot(localWindEcef, u))
        : geometry::Vec3{};
    const double windE = dot(windTan, obsEast);
    const double windN = dot(windTan, obsNorth);
    const double windSpd = std::sqrt(windE * windE + windN * windN);

    for (const ImpactEvent& ev : events) {
        const double cd = std::clamp(dot(u, ev.unitDir), -1.0, 1.0);
        const double ang = core::exact::acos(cd);
        const double groundDistM = ang * geometry::PlanetRadius;
        const double distKm = groundDistM * 0.001;
        if (distKm < out.nearestKm) {
            out.nearestKm = distKm;
            out.nearestKt = ev.tntKilotons;
        }
        if (distKm > kMaxVisibleKm) continue;

        const double tau = calendarSeconds - ev.startSeconds;
        if (tau < 0.0 || tau > ev.durationSec) continue;
        const double surfaceRadius = geometry::PlanetRadius + ev.surfaceAltitudeM;
        const double sourceRadius = surfaceRadius + ev.airburstAltM;
        const geometry::Vec3 delta = ev.unitDir * sourceRadius - observer;
        const double slantM = length(delta);
        // Use the lower local radius as the spherical occluder. Either
        // endpoint above it sees over the geometric horizon.
        const double blockingRadius = std::min(observerRadius, surfaceRadius);
        const double observerHorizon = core::exact::acos(blockingRadius / observerRadius);
        const double sourceHorizon = blockingRadius / core::exact::cos(std::max(0.0, ang - observerHorizon));
        const double rf = std::max(5.0, ev.fireballRadiusM > 0.0 ? ev.fireballRadiusM : 0.002 * core::exact::cbrt(std::max(1.0, ev.energyJoules)));
        const double hAboveHorizon = sourceRadius + rf - sourceHorizon;
        const double visibleDenom = std::min(2.0 * rf, ev.airburstAltM + rf);
        const double visibleFrac = std::clamp(hAboveHorizon / visibleDenom, 0.0, 1.0);

        // 1. Optical bolide / airburst flash (blinding Chelyabinsk-style pulse over first ~8 s).
        if (tau <= 8.0 && visibleFrac > 0.0) {
            const double attack = smooth01(0.0, 0.35, tau);
            const double decay = core::exact::exp(-tau / 1.85);
            const double yieldScale = std::clamp(0.28 + 0.24 * core::exact::log10(std::max(1.0, ev.tntKilotons * 10.0)), 0.15, 1.25);
            const double distFade = 1.0 / (1.0 + core::exact::pow(slantM / 85000.0, 1.6));
            const double flash = std::clamp(attack * decay * yieldScale * distFade * visibleFrac, 0.0, 1.0);
            if (flash > out.flashIntensity) {
                out.flashIntensity = flash;
                out.flashDirEcef = slantM >= 1.0 ? delta * (1.0 / slantM) : u;
            }
        }

        // 2. Collins et al. (2005) sec. 5 fireball thermal radiation pulse & cooling impact-site heat anomaly.
        const double peakThJ = ev.peakThermalJ > 0.0 ? ev.peakThermalJ : (3.0e-3 * ev.energyJoules);
        if (visibleFrac > 0.0 && peakThJ > 1.0) {
            const double atmoTrans = core::exact::exp(-slantM / 180000.0);
            const double effR = std::max(rf, slantM);
            // Airbursts radiate into a full 4*pi sphere; ground strikes into a 2*pi hemisphere (Collins et al. 2005 Eq. 33).
            const double geomArea = (ev.airburstAltM > 0.0 ? 4.0 : 2.0) * std::numbers::pi * effR * effR;
            const double fluence = (peakThJ / geomArea) * visibleFrac * atmoTrans;
            // Fireball radiative duration (Collins et al. 2005 Eq. 35: tau = eta*E / (2*pi*R_f^2*sigma*T*^4) ~ R_f / 77 s).
            const double tRad = std::clamp(rf / 77.0, 0.5, 45.0);
            const double tailFade = 1.0 - smooth01(3.2 * tRad, 4.5 * tRad, tau);
            if (tailFade > 0.0) {
                const double thEnv = smooth01(0.0, 0.25 * tRad, tau) * core::exact::exp(-tau / tRad) * tailFade;
                const double instFlux = (fluence / tRad) * thEnv;
                out.thermalFluxWm2 = std::max(out.thermalFluxWm2, instFlux);
                out.thermalFluenceJm2 = std::max(out.thermalFluenceJm2, fluence * tailFade);
                // Short-term air boundary-layer heating from absorbed thermal flux.
                out.thermalTempRiseK = std::max(out.thermalTempRiseK, std::clamp(instFlux / 1400.0, 0.0, 120.0));
            }
        }
        // Cooling residual surface heat near a fresh ground strike crater (decays over minutes/hours as crust forms).
        if (ev.airburstAltM <= 0.0 && ev.craterDiameterM > 0.0 && ev.waterCavityM <= 0.0) {
            const double rHeat = std::max(30.0, 1.6 * ev.craterDiameterM);
            if (groundDistM < 3.0 * rHeat) {
                const double spatial = core::exact::exp(-(groundDistM / rHeat) * (groundDistM / rHeat));
                const double coolTime = std::clamp(600.0 + 4.0 * ev.craterDiameterM, 600.0, 7200.0);
                const double dT = 240.0 * spatial * core::exact::exp(-tau / coolTime);
                out.thermalTempRiseK = std::max(out.thermalTempRiseK, dT);
            }
        }

        // 3. Real-time downwind advected impact dust plume (Pasquill-Gifford Gaussian puff carried by local wind).
        if (ev.ejectaDustKg > 1.0e3 && tau > 0.0) {
            // ~5% of fine ejecta stays in the surface boundary-layer puff; the rest lofts into global SpectralAir.
            const double dustMass = 0.05 * ev.ejectaDustKg;
            // Displacement from impact site to observer in observer's ENU tangent plane.
            const geometry::Vec3 fromImpact = projectTangent(u - ev.unitDir * cd, u) * groundDistM;
            const double dxE = dot(fromImpact, obsEast);
            const double dyN = dot(fromImpact, obsNorth);
            // Puff centroid advects downwind at local wind speed (capped at 40 m/s synoptic speed).
            const double advScale = windSpd > 40.0 ? (40.0 / windSpd) : 1.0;
            const double advE = windE * advScale * tau;
            const double advN = windN * advScale * tau;
            const double relE = dxE - advE;
            const double relN = dyN - advN;
            const double puffDistSq = relE * relE + relN * relN;
            // Pasquill-Gifford neutral dispersion: lateral spread ~0.09 * downwind travel + initial crater cloud.
            const double sigmaH = std::clamp(std::max(120.0, ev.craterDiameterM * 0.85) + (1.5 + 0.09 * windSpd) * tau, 120.0, 220000.0);
            if (puffDistSq < 16.0 * sigmaH * sigmaH) {
                const double sigmaZ = std::clamp(200.0 + 0.06 * sigmaH, 200.0, kDustScaleHeightM);
                const double vol = 2.0 * std::numbers::pi * sigmaH * sigmaH * sigmaZ;
                const double settle = core::exact::exp(-tau / (6.0 * 3600.0));
                const double conc = (dustMass / vol) * core::exact::exp(-0.5 * puffDistSq / (sigmaH * sigmaH)) * settle;
                out.dustPlumeKgM3 = std::min(kMaxAirDustKgM3, out.dustPlumeKgM3 + conc);
            }
        }

        // 4. Acoustic shockwave / airblast arrival at sound speed (Glasstone & Dolan 1977; Collins et al. 2005 Eqs. 55-58).
        const double arrivalSec = slantM / kSoundMs;
        const double blastTau = tau - arrivalSec;
        if (blastTau >= 0.0 && blastTau <= 18.0 && slantM < 600000.0) {
            const double ktScale = core::exact::cbrt(std::max(0.01, ev.tntKilotons));
            const double zb1 = ev.airburstAltM / ktScale;
            const double r1 = std::max(50.0, groundDistM) / ktScale;
            constexpr double rx = 290.0;
            const auto blastCurve = [&](double rScaled) {
                return 75000.0 * (rx / (4.0 * rScaled)) * (1.0 + 3.0 * core::exact::pow(rx / rScaled, 1.3));
            };
            double peakPa = 0.0;
            if (ev.airburstAltM > 0.0 && zb1 < 550.0) {
                // Mach-stem & regular reflection regimes (Collins et al. 2005 Eqs. 55-57):
                // exponential decay p0 * exp(-beta * r1) below rm1 joins the Mach-stem curve
                // continuously at r1 == rm1 with zero jump.
                const double rm1 = (550.0 * zb1) / (1.2 * std::max(1.0, 550.0 - zb1));
                const double invCbrt2 = 1.0 / core::exact::cbrt(2.0);
                if (r1 >= rm1) {
                    peakPa = blastCurve(std::max(50.0 / ktScale, r1 * invCbrt2));
                } else {
                    const double pBoundary = blastCurve(std::max(50.0 / ktScale, rm1 * invCbrt2));
                    const double p0 = std::max(pBoundary, 3.14e11 * core::exact::pow(std::max(10.0, zb1), -2.6));
                    const double beta = core::exact::log(p0 / std::max(1.0, pBoundary)) / std::max(1.0, rm1);
                    peakPa = p0 * core::exact::exp(-beta * r1);
                }
            } else if (ev.airburstAltM > 0.0) {
                // High-altitude airburst (zb1 >= 550 m, no Mach stem; Collins et al. 2005 Eq. 55):
                // p(r1) = p0 * exp(-beta * r1) with p0 = 3.14e11 * zb1^-2.6 and beta = 34.87 * zb1^-1.73.
                const double p0 = 3.14e11 * core::exact::pow(zb1, -2.6);
                const double beta = 34.87 * core::exact::pow(zb1, -1.73);
                peakPa = p0 * core::exact::exp(-beta * r1);
            } else {
                peakPa = blastCurve(std::max(50.0, slantM) / ktScale);
            }
            peakPa = std::clamp(peakPa, 0.0, 2.0e5);
            const double env = smooth01(0.0, 0.18, blastTau) * core::exact::exp(-blastTau / 3.2);
            const double curPa = peakPa * env;
            if (curPa > out.blastOverpressurePa) {
                out.blastOverpressurePa = curPa;
                out.shakeIntensity = std::clamp(std::sqrt(std::max(0.0, curPa - 40.0) / 8000.0), 0.0, 1.0);
                if (curPa >= 150.0 && blastTau <= 1.2) {
                    out.boomEventId = ev.id;
                    out.boomPeakPa = peakPa;
                }
            }
        }
    }
    return out;
}

} // namespace derivean::impacts
