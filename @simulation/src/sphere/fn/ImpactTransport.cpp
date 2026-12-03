// Cohesive live bolide scheduling, atmospheric ejecta dust injection, fireball thermal pulse,
// and wind-advected local dust plume physics (367 lines):
// Brown et al. (2002) bolide cadence, Collins et al. (2005) / Glasstone & Dolan (1977) blast & thermal radiation,
// Toon et al. (1997) ejecta aerosol loading, and Pasquill-Gifford downwind plume advection.
#include "sphere/fn/ImpactTransport.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/Impacts.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double kLiveWindowSec = 4.0 * 3600.0; // 4-hour deterministic live bolide window
constexpr double kSoundMs = 340.0;
constexpr double kMaxVisibleKm = 1200.0;
constexpr double kPlumeSigmaRad = 0.055;        // ~3.1 deg (~350 km) Gaussian aerosol injection radius on T42 grid
constexpr double kMaxAirDustKgM3 = 5.0e-4;      // matches GeoEvents physical grid-averaged aerosol cap
constexpr double kDustScaleHeightM = 3000.0;    // matches WeatherSample dust scale height

double unitHash(uint64_t h) {
    const uint64_t m = core::scramble(h);
    return (double(m >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

double smooth01(double e0, double e1, double x) {
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

geometry::Vec3 randomSphereDir(uint64_t key) {
    const double z = 2.0 * unitHash(key ^ 0x101ULL) - 1.0;
    const double phi = 2.0 * std::numbers::pi * unitHash(key ^ 0x202ULL);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {r * core::exact::cos(phi), r * core::exact::sin(phi), z};
}

geometry::Vec3 projectTangent(geometry::Vec3 v, geometry::Vec3 u) {
    const geometry::Vec3 t = v - u * dot(v, u);
    const double l = length(t);
    return l > 1e-12 ? (t * (1.0 / l)) : geometry::Vec3{};
}

constexpr double kMaxEventDurationSec = 5400.0;

std::vector<impacts::ImpactEvent> collectImpactEvents(const planet::Planet& planet, double fromSeconds, double toSeconds) {
    std::vector<impacts::ImpactEvent> events;
    if (!planet.grid || planet.topography.elevation.size() != size_t(planet.grid->cells)
        || !std::isfinite(fromSeconds) || !std::isfinite(toSeconds)
        || toSeconds < fromSeconds
        || std::abs(fromSeconds) > 1.0e15 || std::abs(toSeconds) > 1.0e15) return events;

    const bool pointQuery = (toSeconds == fromSeconds);
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double flux = planetaryImpactFlux(planet.time);
    // Brown et al. (2002) terrestrial bolide cadence: ~30 meter-scale (>= 1.0 m, ~0.1 kt)
    // bolides per year globally at flux = 1.0 (~0.0137 per 4-hour window), scaling directly
    // with deep-time bombardment flux during Hadean/LHB.
    constexpr double PresentBolidesPerYear = 30.0;
    constexpr double WindowsPerYear = 365.25 * (86400.0 / kLiveWindowSec);
    constexpr double BrownSlope = 2.70; // Brown et al. (2002) N(>D) ~ D^-2.70
    const double lambda = flux * (PresentBolidesPerYear / WindowsPerYear);

    const int64_t firstWin = int64_t(std::floor((fromSeconds - kMaxEventDurationSec) / kLiveWindowSec));
    const int64_t lastWin = int64_t(std::floor(toSeconds / kLiveWindowSec));
    for (int64_t w = firstWin; w <= lastWin; ++w) {
        const uint64_t winKey = planet.seed ^ (uint64_t(w) * 0x517cc1b727220a95ULL) ^ 0x424f4c494445ULL;
        int count = 0;
        if (lambda <= 20.0) {
            const double expNegLambda = core::exact::exp(-lambda);
            double prod = 1.0;
            const int limit = int(lambda * 6.0) + 32;
            for (int draw = 0; draw < limit; ++draw) {
                prod *= std::max(1.0e-15, unitHash(winKey ^ (uint64_t(draw + 1) * 0x9e3779b97f4a7c15ULL)));
                if (prod <= expNegLambda) break;
                ++count;
            }
        } else {
            const double u1 = std::clamp(unitHash(winKey ^ 0x1111ULL), 1.0e-12, 1.0 - 1.0e-12);
            const double u2 = unitHash(winKey ^ 0x2222ULL);
            const double z = std::sqrt(-2.0 * core::exact::log(u1)) * core::exact::cos(2.0 * std::numbers::pi * u2);
            count = std::clamp(int(std::llround(lambda + std::sqrt(lambda) * z)), 0, 64);
        }
        for (int s = 0; s < count; ++s) {
            const uint64_t key = planet.seed
                               ^ (uint64_t(w) * 0x517cc1b727220a95ULL)
                               ^ (uint64_t(s) * 0x9e3779b97f4a7c15ULL)
                               ^ 0x424f4c494445ULL;

            const double startSec = double(w) * kLiveWindowSec + unitHash(key ^ 0x22ULL) * kLiveWindowSec;
            // Brown et al. (2002) power law N(>D) ~ D^-2.70: meter-scale bolides common, rare Tunguska tail.
            const double uE = std::clamp(unitHash(key ^ 0x33ULL), 1e-6, 1.0);
            const double diamM = std::clamp(1.0 * core::exact::pow(uE, -1.0 / BrownSlope), 1.0, 160.0);
            const double velKmS = 13.5 + 22.0 * unitHash(key ^ 0x44ULL);
            // Shoemaker (1962) sin^2(theta) uniform -> median 45 deg, ~7% shallow oblique (< 15 deg).
            const double sinSq = std::clamp(unitHash(key ^ 0x55ULL), 0.015, 1.0);
            const double angleDeg = core::exact::asin(std::sqrt(sinSq)) * (180.0 / std::numbers::pi);
            const double uKind = unitHash(key ^ 0x66ULL);
            const impacts::ImpactorKind kind = uKind < 0.78 ? impacts::ImpactorKind::Stony : (uKind < 0.90 ? impacts::ImpactorKind::Iron : impacts::ImpactorKind::Comet);

            if (pointQuery) {
                const double age = fromSeconds - startSec;
                if (age < 0.0 || age > kMaxEventDurationSec) continue;
            } else {
                if (startSec >= toSeconds || startSec + kMaxEventDurationSec <= fromSeconds) continue;
            }

            const geometry::Vec3 dir = randomSphereDir(key ^ 0x77ULL);
            const size_t cell = size_t(grid::locateCell(grid, dir));
            const auto environment = sphereImpactEnvironment(planet, cell);
            const auto sc = computeImpactScaling(diamM, velKmS, angleDeg, kind, environment);
            const double durSec = std::clamp(1800.0 + 900.0 * core::exact::log10(std::max(1.0, sc.tntKilotons + 1.0)),
                                             1800.0, kMaxEventDurationSec);
            if (pointQuery) {
                if (fromSeconds - startSec > durSec) continue;
            } else {
                if (startSec + durSec <= fromSeconds) continue;
            }
            const geometry::Vec3 ref = std::abs(dir.z) < 0.9 ? geometry::Vec3{0.0, 0.0, 1.0} : geometry::Vec3{1.0, 0.0, 0.0};
            const geometry::Vec3 t1 = normalized(cross(ref, dir));
            const geometry::Vec3 t2 = cross(dir, t1);
            const double az = 2.0 * std::numbers::pi * unitHash(key ^ 0x88ULL);
            const geometry::Vec3 horizRadiant = t1 * core::exact::cos(az) + t2 * core::exact::sin(az);
            const double thetaRad = angleDeg * (std::numbers::pi / 180.0);
            // Consistent 3D radiant direction matching `angleDeg` above the local horizon.
            const geometry::Vec3 entry = normalized(dir * core::exact::sin(thetaRad) + horizRadiant * core::exact::cos(thetaRad));

            const bool ocean = environment.waterDepthM > 0.0 && planet.ocean.oceanWet.size() == n && planet.ocean.oceanWet[cell] != 0;

            impacts::ImpactEvent ev{};
            ev.id = core::scramble(key);
            ev.unitDir = dir;
            ev.entryDir = entry;
            ev.startSeconds = startSec;
            ev.durationSec = durSec;
            ev.kind = kind;
            ev.diameterM = diamM;
            ev.velocityKmS = velKmS;
            ev.angleDeg = angleDeg;
            ev.rockVelocityMs = sc.rockVelocityMs;
            ev.impactorMassKg = sc.impactorMassKg;
            ev.energyJoules = sc.energyJoules;
            ev.tntKilotons = sc.tntKilotons;
            ev.surfaceAltitudeM = planet.topography.elevation[cell] + environment.waterDepthM;
            ev.airburstAltM = sc.airburst ? sc.airburstAltM : 0.0;
            ev.craterDiameterM = sc.airburst ? 0.0 : sc.finalDiameterM;
            ev.ellipticity = sc.ellipticity;
            ev.penetrationDepthM = sc.penetrationDepthM;
            ev.gougeLengthM = sc.gougeLengthM;
            ev.survivingMassKg = sc.survivingMassKg;
            // Water traps most rock ejecta from a surface hit in any basin.
            ev.ejectaDustKg = sc.ejectaDustKg * (sc.waterCavityM > 0.0 ? 0.15 : 1.0);
            ev.fireballRadiusM = sc.fireballRadiusM;
            ev.peakThermalJ = sc.peakThermalJ;
            ev.waterCavityM = sc.waterCavityM;
            ev.waterEnergyJoules = sc.waterEnergyJoules;
            ev.overOcean = ocean;
            events.push_back(ev);
        }
    }
    return events;
}

void injectSingleEventDust(SpectralAir& air, const impacts::ImpactEvent& ev, double effectiveDt) {
    if (ev.ejectaDustKg <= 1.0e3 || !(effectiveDt > 0.0)) return;
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const double invTwoSigmaSq = 1.0 / (2.0 * kPlumeSigmaRad * kPlumeSigmaRad);
    const double cosCutoff = core::exact::cos(kPlumeSigmaRad * 3.5);
    const double plumeAreaM2 = 2.0 * std::numbers::pi * (kPlumeSigmaRad * geometry::PlanetRadius) * (kPlumeSigmaRad * geometry::PlanetRadius);
    const double plumeVolM3 = plumeAreaM2 * kDustScaleHeightM;

    const double releaseSec = std::max(1800.0, ev.durationSec);
    const double peakRateKgM3S = (ev.ejectaDustKg / plumeVolM3) / releaseSec;
    if (peakRateKgM3S <= 1.0e-14) return;

    // Shift source slightly downrange along oblique entry trajectory.
    const geometry::Vec3 downrange = projectTangent(ev.entryDir * -1.0, ev.unitDir);
    const double shiftRad = (ev.angleDeg < 30.0 && length(downrange) > 0.5) ? (0.015 * smooth01(30.0, 8.0, ev.angleDeg)) : 0.0;
    const geometry::Vec3 center = shiftRad > 0.0 ? normalized(ev.unitDir + downrange * shiftRad) : ev.unitDir;
    const double centerZ = center.z;

    for (int j = 0; j < nLat; ++j) {
        const double sinL = b.mu[size_t(j)];
        if (std::abs(sinL - centerZ) > 0.35) continue;
        const double cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const double lon = 2.0 * std::numbers::pi * double(i) / double(nLon);
            const double cosAng = cosL * core::exact::cos(lon) * center.x
                                + cosL * core::exact::sin(lon) * center.y
                                + sinL * centerZ;
            if (cosAng < cosCutoff) continue;
            const double ang = core::exact::acos(std::clamp(cosAng, -1.0, 1.0));
            const double w = core::exact::exp(-(ang * ang) * invTwoSigmaSq);
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            air.dust[idx] = std::min(kMaxAirDustKgM3, air.dust[idx] + peakRateKgM3S * w * effectiveDt);
        }
    }
}

} // namespace

std::vector<impacts::ImpactEvent> activeImpactEvents(const planet::Planet& planet, double calendarSeconds) {
    return collectImpactEvents(planet, calendarSeconds, calendarSeconds);
}

std::vector<impacts::ImpactEvent> impactEventsInWindow(const planet::Planet& planet,
                                              double fromSeconds, double toSeconds) {
    return collectImpactEvents(planet, fromSeconds, toSeconds);
}

void injectImpactEjectaDust(SpectralAir& air, const planet::Planet& planet,
                            const std::vector<impacts::ImpactEvent>& events, double dt) {
    if (events.empty() || !(dt > 0.0) || !std::isfinite(dt) || air.dust.empty()) return;
    (void)planet;
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    if (nLat <= 0 || nLon <= 0 || air.dust.size() != size_t(nLat) * size_t(nLon)
        || b.mu.size() != size_t(nLat) || b.cosLat.size() != size_t(nLat)) return;

    for (const impacts::ImpactEvent& ev : events) {
        injectSingleEventDust(air, ev, dt);
    }
}

void injectImpactEjectaDustForWindow(SpectralAir& air, const planet::Planet& planet,
                                     double fromSeconds, double dt) {
    if (!(dt > 0.0) || !std::isfinite(dt) || !std::isfinite(fromSeconds) || air.dust.empty()) return;
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    if (nLat <= 0 || nLon <= 0 || air.dust.size() != size_t(nLat) * size_t(nLon)
        || b.mu.size() != size_t(nLat) || b.cosLat.size() != size_t(nLat)) return;

    const double toSeconds = fromSeconds + dt;
    const std::vector<impacts::ImpactEvent> events = collectImpactEvents(planet, fromSeconds, toSeconds);
    for (const impacts::ImpactEvent& ev : events) {
        const double overlap = std::max(0.0, std::min(toSeconds, ev.startSeconds + ev.durationSec)
                                           - std::max(fromSeconds, ev.startSeconds));
        if (overlap > 0.0) injectSingleEventDust(air, ev, overlap);
    }
}

impacts::ImpactLocalEffect impactEffectAt(const std::vector<impacts::ImpactEvent>& events, geometry::Vec3 observerUnitDir,
                                 double calendarSeconds, geometry::Vec3 localWindEcef, double observerAltitudeM) {
    impacts::ImpactLocalEffect out{};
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

    for (const impacts::ImpactEvent& ev : events) {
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
            // Fireball radiative duration scales with R_f (Collins et al. 2005 eq. 35, ~2..45 s).
            const double tRad = std::clamp(rf / 25.0, 2.0, 45.0);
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

} // namespace derivean::sim
