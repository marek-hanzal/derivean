#include "seismology/fn/GeoEvents.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::seismology {
namespace {

constexpr double QuakeWindowSec = 6.0 * 3600.0; // 6-hour cadence window per seismic zone

// Deterministic uniform double in (0, 1) from 64-bit hash.
double unitHash(uint64_t h) {
    const uint64_t m = core::scramble(h);
    return (double(m >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

std::vector<GeoEvent> geoEvents(uint64_t seed, const std::vector<GeoSite>& sites,
                                double calendarSeconds, double tsunamiHistory) {
    std::vector<GeoEvent> events;
    if (sites.empty() || !std::isfinite(calendarSeconds) || std::abs(calendarSeconds) > 1.0e15) return events;

    for (const GeoSite& site : sites) {
        if (site.kind != GeoEventKind::Earthquake) continue;
        if (tsunamiHistory > 0.0 && !(site.submarine && site.thrust)) continue;
        constexpr double windowSec = QuakeWindowSec;
        const int64_t baseWin = int64_t(std::floor(calendarSeconds / windowSec));

        // A rupture can have ended long before its wave reaches another coast.
        const int64_t firstWin = tsunamiHistory > 0.0
            ? int64_t(std::floor((calendarSeconds - tsunamiHistory) / windowSec)) : baseWin - 1;
        for (int64_t w = firstWin; w <= baseWin; ++w) {
            const uint64_t key = seed
                               ^ (uint64_t(site.cell) * 0x9e3779b97f4a7c15ULL)
                               ^ (uint64_t(w) * 0xbf58476d1ce4e5b9ULL)
                               ^ 0x5155414b45ULL;
            const double roll = unitHash(key ^ 0x11ULL);
            if (roll >= 0.06 + 0.14 * site.activity) continue;

            const double offsetSec = unitHash(key ^ 0x22ULL) * windowSec;
            const double startSec = double(w) * windowSec + offsetSec;
            const double uMag = unitHash(key ^ 0x33ULL);

            GeoEvent ev{};
            ev.id = core::scramble(key);
            ev.kind = site.kind;
            ev.unitDir = site.unitDir;
            ev.startSeconds = startSec;
            ev.submarine = site.submarine;
            ev.cell = site.cell;

            // Gutenberg & Richter (1944): b = 1.0 exponential tail, Mw in [5.5, 9.0].
            const double mw = std::clamp(5.5 - core::exact::log10(std::max(1.0e-4, uMag)), 5.5, 9.0);
            ev.magnitude = mw;
            // Kanamori (1977): log10(E_s [J]) = 1.5 * Mw + 4.8.
            ev.energyJoules = core::exact::pow(10.0, 1.5 * mw + 4.8);
            ev.durationSec = 900.0 + 900.0 * (mw - 5.5);
            // Sub-grid weak sources are omitted from the long-wave model (credits/planet.md).
            ev.tsunamiSource = site.submarine && site.thrust && mw >= 6.5;

            const double age = calendarSeconds - ev.startSeconds;
            if (age >= 0.0 && (tsunamiHistory > 0.0 ? ev.tsunamiSource && age <= tsunamiHistory : age <= ev.durationSec)) {
                events.push_back(ev);
            }
        }
    }
    return events;
}

} // namespace

std::vector<GeoEvent> activeEarthquakes(uint64_t seed, const std::vector<GeoSite>& sites,
                                        double calendarSeconds) {
    return geoEvents(seed, sites, calendarSeconds, 0.0);
}

std::vector<GeoEvent> recentTsunamiSources(uint64_t seed, const std::vector<GeoSite>& sites,
                                           double calendarSeconds, double historySeconds) {
    return geoEvents(seed, sites, calendarSeconds, historySeconds);
}

GeoEventSummary summarizeGeoEvents(const std::vector<GeoEvent>& events, geometry::Vec3 unitDir) {
    GeoEventSummary sum{};
    const geometry::Vec3 u = normalized(unitDir);
    for (const GeoEvent& ev : events) {
        const double distKm = core::exact::acos(std::clamp(dot(u, ev.unitDir), -1.0, 1.0)) * geometry::PlanetRadius * 0.001;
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

SeismicArrival querySeismicArrival(const GeoEvent& ev, geometry::Vec3 unitDir, double calendarSeconds) {
    SeismicArrival out{};
    if (ev.kind != GeoEventKind::Earthquake) return out;
    const geometry::Vec3 obs = normalized(unitDir);
    const geometry::Vec3 src = normalized(ev.unitDir);
    out.angularDistRad = core::exact::acos(std::clamp(dot(obs, src), -1.0, 1.0));
    out.distanceKm = out.angularDistRad * geometry::PlanetRadius * 0.001;
    out.travelSeconds = out.distanceKm / SeismicShearWaveKmS;

    if (!std::isfinite(calendarSeconds) || !std::isfinite(ev.startSeconds)
        || !std::isfinite(ev.durationSec) || ev.durationSec < 0.0) {
        return out;
    }

    const double endSec = ev.startSeconds + ev.durationSec;
    const double arrivalSec = ev.startSeconds + out.travelSeconds;
    if (out.distanceKm > SeismicMaxFeltDistKm || arrivalSec > endSec
        || calendarSeconds < ev.startSeconds || calendarSeconds > endSec) {
        return out;
    }

    out.eligible = true;
    const double tau = calendarSeconds - arrivalSec;
    if (tau >= 0.0) {
        out.arrived = true;
        out.etaSeconds = 0.0;
        out.elapsedSinceArrivalSec = tau;
    } else {
        out.arrived = false;
        out.etaSeconds = -tau;
        out.elapsedSinceArrivalSec = 0.0;
    }
    return out;
}

SeismicShaking seismicShakingAt(const std::vector<GeoEvent>& events, geometry::Vec3 unitDir, double calendarSeconds) {
    SeismicShaking out{};
    if (events.empty() || !std::isfinite(calendarSeconds)) return out;
    constexpr double FocalDepthKm = 7.3; // Joyner & Boore (1981) effective shallow fault depth h = 7.3 km

    for (const GeoEvent& ev : events) {
        const SeismicArrival arrival = querySeismicArrival(ev, unitDir, calendarSeconds);
        if (!arrival.arrived) continue;
        const double distKm = arrival.distanceKm;
        const double tau = arrival.elapsedSinceArrivalSec;

        // Joyner & Boore (1981): log10(PGA/g) = -1.02 + 0.249*Mw - log10(R) - 0.00255*R, R = sqrt(d^2 + h^2).
        const double r = std::sqrt(distKm * distKm + FocalDepthKm * FocalDepthKm);
        const double logPga = -1.02 + 0.249 * ev.magnitude - core::exact::log10(r) - 0.00255 * r;
        const double peakPga = std::clamp(core::exact::pow(10.0, logPga), 0.0, 2.5);

        const double mainDur = 24.0 + 28.0 * std::max(0.0, ev.magnitude - 5.5);
        double env = 0.0;
        if (tau <= mainDur) {
            const double attack = std::clamp(tau / 2.5, 0.0, 1.0);
            env = attack * core::exact::exp(-tau / (mainDur * 0.45));
        } else if (distKm < 160.0) {
            // Intermittent near-field aftershock tremor while the rupture sequence stays active.
            const double pulse = 0.5 + 0.5 * core::exact::sin(tau * 0.17 + double(ev.id & 0xFFu));
            env = 0.22 * pulse * pulse * core::exact::exp(-distKm / 90.0);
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

} // namespace derivean::seismology
