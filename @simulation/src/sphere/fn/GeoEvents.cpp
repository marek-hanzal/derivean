// Cohesive spherical seismic & volcanic geodynamics (~295 lines): site extraction, Gutenberg-Richter/Kanamori/VEI
// event scheduling, Joyner-Boore (1981) GMPE ground motion, Mastin (2009) Plinian column scaling & ash injection.
#include "sphere/fn/GeoEvents.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double QuakeWindowSec = 6.0 * 3600.0;    // 6-hour cadence window per seismic zone
constexpr double EruptionWindowSec = 24.0 * 3600.0; // 24-hour cadence window per volcanic vent
constexpr double MinSiteCosSep = 0.9948;            // ~5.8 deg (~650 km) spacing between distinct sites
constexpr double AshPlumeSigmaRad = 0.062;          // ~3.5 deg (~395 km) Gaussian source radius on T42 grid
constexpr double MaxAirAshKgM3 = 5.0e-4;            // physical cap on grid-averaged ash concentration

// Deterministic uniform double in (0, 1) from 64-bit hash.
double unitHash(uint64_t h) {
    const uint64_t m = scramble(h);
    return (double(m >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

struct CandidateSite {
    int32_t cell{};
    double score{};
    bool submarine{};
    bool thrust{};
};

void pickSpacedSites(const IcoGrid& grid, std::vector<CandidateSite>& cands, GeoEventKind kind,
                     size_t maxCount, std::vector<GeoSite>& out) {
    if (cands.empty()) return;
    std::sort(cands.begin(), cands.end(), [](const CandidateSite& a, const CandidateSite& b) {
        return a.score != b.score ? (a.score > b.score) : (a.cell < b.cell);
    });
    const double maxScore = std::max(cands.front().score, 1e-18);
    std::vector<Vec3> picked;
    picked.reserve(maxCount);
    for (const auto& c : cands) {
        if (picked.size() >= maxCount) break;
        const Vec3 u = grid.centre[size_t(c.cell)];
        bool tooClose = false;
        for (const Vec3& p : picked) {
            if (dot(u, p) > MinSiteCosSep) {
                tooClose = true;
                break;
            }
        }
        if (tooClose) continue;
        picked.push_back(u);
        out.push_back(GeoSite{
            .unitDir = u,
            .cell = c.cell,
            .kind = kind,
            .submarine = c.submarine,
            .activity = std::clamp(0.25 + 0.75 * (c.score / maxScore), 0.15, 1.0),
            .thrust = c.thrust,
        });
    }
}

} // namespace

std::vector<GeoSite> extractGeoSites(const SpherePlanet& planet) {
    std::vector<GeoSite> sites;
    if (!planet.grid) return sites;
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.divergence.size() != n || planet.strainRate.size() != n || planet.basement.size() != n) return sites;

    std::vector<CandidateSite> quakeCands;
    std::vector<CandidateSite> volcCands;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double div = double(planet.divergence[i]);
        const double strain = double(planet.strainRate[i]);
        const double magma = planet.magmaShare.size() == n ? double(planet.magmaShare[i]) : 0.0;
        const bool isArc = planet.basement[i] == Basement::Arc;
        const bool wet = planet.surfaceWater > 0.0 && planet.oceanWet.size() == n && planet.oceanWet[i] != 0;

        // Subduction megathrusts (-div) and high-strain transform/collisional faults require solid brittle lithosphere.
        const double quakeScore = std::max(0.0, -div) * 1.4 + strain * 0.65;
        if (planet.tectonics.nucleated && magma < 0.5 && quakeScore > 2.5e-10) {
            // On the resolved grid, compression comparable to total strain selects thrust
            // candidates. This gate excludes transform faults and dry sources (credits/planet.md).
            quakeCands.push_back({c, quakeScore, wet, -div >= std::max(2.5e-10, 0.5 * strain)});
        }

        // Volcanic arcs, active magmatic hotspots, and spreading rift zones.
        const double volcScore = magma * 3.0 + (isArc ? 0.85 : 0.0) + std::max(0.0, div) * 1.2e9;
        if (volcScore > 0.35) {
            volcCands.push_back({c, volcScore, wet});
        }
    }

    pickSpacedSites(grid, quakeCands, GeoEventKind::Earthquake, 32, sites);
    pickSpacedSites(grid, volcCands, GeoEventKind::Eruption, 24, sites);
    return sites;
}

namespace {

std::vector<GeoEvent> geoEvents(const SpherePlanet& planet, const std::vector<GeoSite>& sites,
                                double calendarSeconds, double tsunamiHistory) {
    std::vector<GeoEvent> events;
    if (sites.empty() || !std::isfinite(calendarSeconds) || std::abs(calendarSeconds) > 1.0e15) return events;

    for (const GeoSite& site : sites) {
        const bool isQuake = site.kind == GeoEventKind::Earthquake;
        if (tsunamiHistory > 0.0 && !(isQuake && site.submarine && site.thrust)) continue;
        const double windowSec = isQuake ? QuakeWindowSec : EruptionWindowSec;
        const int64_t baseWin = int64_t(std::floor(calendarSeconds / windowSec));

        // A rupture can have ended long before its wave reaches another coast.
        const int64_t firstWin = tsunamiHistory > 0.0
            ? int64_t(std::floor((calendarSeconds - tsunamiHistory) / windowSec)) : baseWin - 1;
        for (int64_t w = firstWin; w <= baseWin; ++w) {
            const uint64_t key = planet.seed
                               ^ (uint64_t(site.cell) * 0x9e3779b97f4a7c15ULL)
                               ^ (uint64_t(w) * 0xbf58476d1ce4e5b9ULL)
                               ^ (isQuake ? 0x5155414b45ULL : 0x564f4c4341ULL);
            const double roll = unitHash(key ^ 0x11ULL);
            const double prob = isQuake ? (0.06 + 0.14 * site.activity) : (0.05 + 0.13 * site.activity);
            if (roll >= prob) continue;

            const double offsetSec = unitHash(key ^ 0x22ULL) * windowSec;
            const double startSec = double(w) * windowSec + offsetSec;
            const double uMag = unitHash(key ^ 0x33ULL);

            GeoEvent ev{};
            ev.id = scramble(key);
            ev.kind = site.kind;
            ev.unitDir = site.unitDir;
            ev.startSeconds = startSec;
            ev.submarine = site.submarine;
            ev.cell = site.cell;

            if (isQuake) {
                // Gutenberg & Richter (1944): b = 1.0 exponential tail, Mw in [5.5, 9.0].
                const double mw = std::clamp(5.5 - exact::log10(std::max(1.0e-4, uMag)), 5.5, 9.0);
                ev.magnitude = mw;
                // Kanamori (1977): log10(E_s [J]) = 1.5 * Mw + 4.8.
                ev.energyJoules = exact::pow(10.0, 1.5 * mw + 4.8);
                ev.durationSec = 900.0 + 900.0 * (mw - 5.5);
                // Sub-grid weak sources are omitted from the long-wave model (credits/planet.md).
                ev.tsunamiSource = site.submarine && site.thrust && mw >= 6.5;
            } else {
                // Newhall & Self (1982): VEI 2..6 exponential frequency distribution.
                const double vei = std::clamp(2.0 - 1.35 * exact::log10(std::max(1.0e-3, uMag)), 2.0, 6.0);
                ev.magnitude = vei;
                ev.energyJoules = exact::pow(10.0, 11.5 + 0.9 * vei);
                ev.durationSec = (3.0 + 2.5 * (vei - 2.0)) * 3600.0;
                // Peak ash injection rate (kg/m³/s) scaling exponentially with VEI so VEI 3..5 form visible downwind plumes.
                ev.ashFluxKgM3S = 1.4e-10 * exact::pow(4.2, vei - 2.0);
            }

            const double age = calendarSeconds - ev.startSeconds;
            if (age >= 0.0 && (tsunamiHistory > 0.0 ? ev.tsunamiSource && age <= tsunamiHistory : age <= ev.durationSec)) {
                events.push_back(ev);
            }
        }
    }
    return events;
}

} // namespace

std::vector<GeoEvent> activeGeoEvents(const SpherePlanet& planet, const std::vector<GeoSite>& sites,
                                      double calendarSeconds) {
    return geoEvents(planet, sites, calendarSeconds, 0.0);
}

std::vector<GeoEvent> recentTsunamiSources(const SpherePlanet& planet, const std::vector<GeoSite>& sites,
                                           double calendarSeconds, double historySeconds) {
    return geoEvents(planet, sites, calendarSeconds, historySeconds);
}

void injectVolcanicAsh(SpectralAir& air, const SpherePlanet& planet, const std::vector<GeoEvent>& events, double dt) {
    if (events.empty() || !(dt > 0.0) || !std::isfinite(dt) || air.dust.empty()) return;
    (void)planet;
    const SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    if (nLat <= 0 || nLon <= 0 || air.dust.size() != size_t(nLat) * size_t(nLon)
        || b.mu.size() != size_t(nLat) || b.cosLat.size() != size_t(nLat)) return;
    const double invTwoSigmaSq = 1.0 / (2.0 * AshPlumeSigmaRad * AshPlumeSigmaRad);
    const double cosCutoff = exact::cos(AshPlumeSigmaRad * 3.5);

    for (const GeoEvent& ev : events) {
        if (ev.kind != GeoEventKind::Eruption || ev.ashFluxKgM3S <= 0.0) continue;
        const double ventZ = ev.unitDir.z;
        for (int j = 0; j < nLat; ++j) {
            const double sinL = b.mu[size_t(j)];
            // Quick latitude reject before inner longitude loop.
            if (std::abs(sinL - ventZ) > 0.35) continue;
            const double cosL = b.cosLat[size_t(j)];
            for (int i = 0; i < nLon; ++i) {
                const double lon = 2.0 * std::numbers::pi * double(i) / double(nLon);
                const double cosAng = cosL * exact::cos(lon) * ev.unitDir.x
                                    + cosL * exact::sin(lon) * ev.unitDir.y
                                    + sinL * ventZ;
                if (cosAng < cosCutoff) continue;
                const double ang = exact::acos(std::clamp(cosAng, -1.0, 1.0));
                const double w = exact::exp(-(ang * ang) * invTwoSigmaSq);
                const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                air.dust[idx] = std::min(MaxAirAshKgM3, air.dust[idx] + ev.ashFluxKgM3S * w * dt);
            }
        }
    }
}

GeoEventSummary summarizeGeoEvents(const std::vector<GeoEvent>& events, Vec3 unitDir) {
    GeoEventSummary sum{};
    const Vec3 u = normalized(unitDir);
    for (const GeoEvent& ev : events) {
        const double distKm = exact::acos(std::clamp(dot(u, ev.unitDir), -1.0, 1.0)) * PlanetRadius * 0.001;
        if (ev.kind == GeoEventKind::Earthquake) {
            ++sum.activeQuakes;
            if (distKm < sum.nearestQuakeKm) {
                sum.nearestQuakeKm = distKm;
                sum.nearestQuakeMw = ev.magnitude;
            }
        } else {
            ++sum.activeEruptions;
            if (distKm < sum.nearestEruptionKm) {
                sum.nearestEruptionKm = distKm;
                sum.nearestEruptionVei = ev.magnitude;
            }
        }
    }
    return sum;
}

SeismicShaking seismicShakingAt(const std::vector<GeoEvent>& events, Vec3 unitDir, double calendarSeconds) {
    SeismicShaking out{};
    if (events.empty() || !std::isfinite(calendarSeconds)) return out;
    const Vec3 u = normalized(unitDir);
    constexpr double ShearWaveKmS = 3.5;     // crustal S-wave arrival speed (km/s)
    constexpr double FocalDepthKm = 7.3;     // Joyner & Boore (1981) effective shallow fault depth h = 7.3 km
    constexpr double MaxFeltDistKm = 650.0;

    for (const GeoEvent& ev : events) {
        if (ev.kind != GeoEventKind::Earthquake) continue;
        const double distKm = exact::acos(std::clamp(dot(u, ev.unitDir), -1.0, 1.0)) * PlanetRadius * 0.001;
        if (distKm > MaxFeltDistKm) continue;
        const double tau = calendarSeconds - (ev.startSeconds + distKm / ShearWaveKmS);
        if (tau < 0.0 || calendarSeconds > ev.startSeconds + ev.durationSec) continue;

        // Joyner & Boore (1981): log10(PGA/g) = -1.02 + 0.249*Mw - log10(R) - 0.00255*R, R = sqrt(d^2 + h^2).
        const double r = std::sqrt(distKm * distKm + FocalDepthKm * FocalDepthKm);
        const double logPga = -1.02 + 0.249 * ev.magnitude - exact::log10(r) - 0.00255 * r;
        const double peakPga = std::clamp(exact::pow(10.0, logPga), 0.0, 2.5);

        const double mainDur = 24.0 + 28.0 * std::max(0.0, ev.magnitude - 5.5);
        double env = 0.0;
        if (tau <= mainDur) {
            const double attack = std::clamp(tau / 2.5, 0.0, 1.0);
            env = attack * exact::exp(-tau / (mainDur * 0.45));
        } else if (distKm < 160.0) {
            // Intermittent near-field aftershock tremor while the rupture sequence stays active.
            const double pulse = 0.5 + 0.5 * exact::sin(tau * 0.17 + double(ev.id & 0xFFu));
            env = 0.22 * pulse * pulse * exact::exp(-distKm / 90.0);
        }
        const double pga = peakPga * env;
        if (pga > out.pgaG) {
            out.pgaG = pga;
            out.nearestMw = ev.magnitude;
            out.nearestKm = distKm;
            out.eventId = ev.id;
        }
    }
    if (out.pgaG >= 0.004) {
        out.intensity01 = std::clamp(std::sqrt(out.pgaG / 0.45), 0.0, 1.0);
    } else {
        out = SeismicShaking{};
    }
    return out;
}

PlinianColumn plinianColumnOf(const GeoEvent& eruption) {
    if (eruption.kind != GeoEventKind::Eruption || !std::isfinite(eruption.magnitude)) return {};
    // Mastin et al. (2009): H(km) = 2.0 * V_DRE^(0.241) where dense-rock volume rate V_DRE (m³/s) scales
    // ~10^(1.00 * VEI - 0.10) across VEI 2 (~5.8 km), VEI 3 (~10 km), VEI 4 (~17.5 km), VEI 5 (~30 km), VEI 6 (~42 km).
    const double vei = std::clamp(eruption.magnitude, 1.0, 7.0);
    const double vDreM3S = exact::pow(10.0, 1.00 * vei - 0.10);
    const double heightKm = std::clamp(2.0 * exact::pow(vDreM3S, 0.241), 3.0, 42.0);
    const double heightM = heightKm * 1000.0;
    const double umbrellaR = std::clamp(heightM * (0.38 + 0.08 * std::max(0.0, vei - 2.0)), 1400.0, 32000.0);
    const double ventR = std::clamp(heightM * 0.045, 160.0, 1800.0);
    return {heightM, umbrellaR, ventR};
}

} // namespace derivean::sim
