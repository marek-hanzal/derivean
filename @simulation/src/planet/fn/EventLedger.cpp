#include "planet/fn/EventLedger.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/type/Planet.hpp"
#include "planet/type/World.hpp"
#include "tsunami/fn/Tsunami.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <unordered_set>

namespace derivean::planet {
namespace {

constexpr double SeismicWaveSpeedMs = 3500.0;    // crustal/surface shear-wave speed (m/s)
constexpr double DefaultAbyssalDepthM = 3700.0;  // Charette & Smith (2010) mean Earth ocean depth (m)
constexpr double LocalEruptionRadiusKm = 250.0;  // near-field volcanic plume / fallout horizon (km)
constexpr double MajorHurricaneMinWindMs = 33.0; // Saffir-Simpson Cat 1 threshold (Schott et al. 2012)

geometry::Vec3 unitOrDefault(geometry::Vec3 v) {
    const double l = length(v);
    return l > 1e-12 ? v * (1.0 / l) : geometry::Vec3{0.0, 0.0, 1.0};
}

double greatCircleAngle(geometry::Vec3 a, geometry::Vec3 b) {
    return core::exact::acos(std::clamp(dot(a, b), -1.0, 1.0));
}

// Samples wet ocean depth along the great-circle arc from `src` to `obs` for Airy shallow-water c = sqrt(g * H).
double meanOceanDepthAlongArc(const Planet& planet, geometry::Vec3 src, geometry::Vec3 obs, double fallbackDepthM) {
    if (planet.grid && planet.ocean.surfaceWater > 0.0) {
        const size_t n = size_t(planet.grid->cells);
        if (planet.ocean.oceanWet.size() == n && planet.topography.elevation.size() == n) {
            const double ang = greatCircleAngle(src, obs);
            geometry::Vec3 tangent{};
            if (ang > 1e-6 && ang < std::numbers::pi - 1e-6) {
                tangent = unitOrDefault(obs - src * dot(src, obs));
            } else {
                const geometry::Vec3 ref = std::abs(src.z) < 0.9 ? geometry::Vec3{0.0, 0.0, 1.0} : geometry::Vec3{1.0, 0.0, 0.0};
                tangent = unitOrDefault(cross(src, ref));
            }
            constexpr int ArcSamples = 32;
            int32_t hint = -1;
            double depthSum = 0.0;
            int wetCount = 0;
            for (int k = 0; k < ArcSamples; ++k) {
                const double theta = ang * ((double(k) + 0.5) / double(ArcSamples));
                const geometry::Vec3 p = unitOrDefault(src * core::exact::cos(theta) + tangent * core::exact::sin(theta));
                const int32_t cell = grid::locateCell(*planet.grid, p, hint);
                hint = cell;
                if (planet.ocean.oceanWet[size_t(cell)] != 0) {
                    depthSum += std::max(1.0, planet.ocean.seaLevel - double(planet.topography.elevation[size_t(cell)]));
                    ++wetCount;
                }
            }
            if (wetCount > 0) return depthSum / double(wetCount);
            double globalSum = 0.0;
            size_t globalWet = 0;
            for (size_t i = 0; i < n; ++i) {
                if (planet.ocean.oceanWet[i] != 0) {
                    globalSum += std::max(1.0, planet.ocean.seaLevel - double(planet.topography.elevation[i]));
                    ++globalWet;
                }
            }
            if (globalWet > 0) return globalSum / double(globalWet);
        }
    }
    return fallbackDepthM > 0.0 ? fallbackDepthM : DefaultAbyssalDepthM;
}

bool shockNewer(const DeepTimeShock& a, const DeepTimeShock& b) {
    return a.timeYears != b.timeYears ? (a.timeYears > b.timeYears) : (a.id > b.id);
}

} // namespace

std::vector<ActiveGlobalEvent> queryActiveGlobalEvents(const World& world, geometry::Vec3 observerUnitDir) {
    std::vector<ActiveGlobalEvent> out;
    const geometry::Vec3 obs = unitOrDefault(observerUnitDir);
    const double now = world.instant.seconds;
    std::unordered_set<uint64_t> seenTsunamis, seenEruptions;
    std::unordered_set<int32_t> seenEruptionCells;

    auto pushTsunami = [&](uint64_t id, geometry::Vec3 srcDir, double startSec, double mw, double ampM, double srcDepthM) {
        const double elapsed = now - startSec;
        if (elapsed < 0.0 || elapsed > tsunami::TsunamiHistorySeconds) return;
        const double ang = greatCircleAngle(obs, srcDir);
        const double distM = ang * geometry::PlanetRadius;
        const double meanDepth = meanOceanDepthAlongArc(world.planet, srcDir, obs, srcDepthM);
        const double travelSec = distM / std::sqrt(physics::Gravity * std::max(1.0, meanDepth));
        const double rem = travelSec - elapsed;
        seenTsunamis.insert(id);
        out.push_back({id, ActiveGlobalEventKind::Tsunami, srcDir, ang, distM * 0.001, mw, ampM,
                       rem > 0.0 ? rem : 0.0, true, rem <= 0.0, std::clamp((mw - 6.5) / 2.5, 0.35, 1.0), 1u});
    };

    if (world.planet.grid) {
        for (const auto& src : world.tsunamis.sources) {
            if (src.route >= world.tsunamis.routes.size()) continue;
            const int32_t cell = world.tsunamis.routes[src.route].source;
            if (cell < 0 || cell >= world.planet.grid->cells) continue;
            double mw = 0.0;
            for (const auto& ev : world.activeEvents) {
                if (ev.id == src.id) { mw = ev.magnitude; break; }
            }
            if (!(mw > 0.0)) {
                const double areaKm2 = std::max(1.0, std::numbers::pi * src.radius * src.radius * 1.0e-6);
                mw = std::clamp((core::exact::log10(areaKm2) + 3.99) / 0.98, 6.5, 9.5);
            }
            pushTsunami(src.id, unitOrDefault(world.planet.grid->centre[size_t(cell)]),
                        src.start, mw, src.amplitude, src.depth);
        }
    }

    auto pushEruption = [&](const seismology::GeoEvent& ev) {
        if (!seenEruptions.insert(ev.id).second) return;
        if (ev.cell >= 0) seenEruptionCells.insert(ev.cell);
        const geometry::Vec3 src = unitOrDefault(ev.unitDir);
        const double ang = greatCircleAngle(obs, src);
        const double distKm = ang * geometry::PlanetRadius * 0.001;
        out.push_back({ev.id, ActiveGlobalEventKind::Eruption, src, ang, distKm, ev.magnitude,
                       ev.ashRateKgS > 0.0 ? ev.ashRateKgS : ev.eruptionRateKgS, 0.0, false,
                       distKm <= LocalEruptionRadiusKm, std::clamp((ev.magnitude - 1.5) / 4.5, 0.25, 1.0),
                       uint8_t(ev.submarine ? 1u : 0u)});
    };

    for (const auto& ev : world.activeEvents) {
        if (ev.kind == seismology::GeoEventKind::Eruption) { pushEruption(ev); continue; }
        const geometry::Vec3 src = unitOrDefault(ev.unitDir);
        const double ang = greatCircleAngle(obs, src);
        const double distM = ang * geometry::PlanetRadius;
        if (ev.magnitude >= 8.0) {
            const double rem = (distM / SeismicWaveSpeedMs) - (now - ev.startSeconds);
            out.push_back({ev.id, ActiveGlobalEventKind::MajorEarthquake, src, ang, distM * 0.001, ev.magnitude,
                           ev.energyJoules, rem > 0.0 ? rem : 0.0, true, rem <= 0.0,
                           std::clamp((ev.magnitude - 7.5) / 1.5, 0.40, 1.0), uint8_t(ev.submarine ? 1u : 0u)});
        }
        if (ev.submarine && (ev.tsunamiSource || ev.magnitude >= 7.0) && !seenTsunamis.contains(ev.id)) {
            pushTsunami(ev.id, src, ev.startSeconds, ev.magnitude, 0.0, DefaultAbyssalDepthM);
        }
    }

    for (const auto& ev : world.visibleEruptions) {
        if (ev.kind == seismology::GeoEventKind::Eruption
            && now >= ev.startSeconds && now <= ev.startSeconds + ev.durationSec) {
            pushEruption(ev);
        }
    }
    for (const auto& [siteId, region] : world.volcanicFlows.regions) {
        if (seenEruptionCells.contains(siteId) || (region.mobile[0].empty() && region.mobile[1].empty())) continue;
        const geometry::Vec3 src = unitOrDefault(region.anchor.up);
        const double ang = greatCircleAngle(obs, src);
        const double distKm = ang * geometry::PlanetRadius * 0.001;
        out.push_back({region.source != 0 ? region.source : uint64_t(siteId + 1), ActiveGlobalEventKind::Eruption,
                       src, ang, distKm, 2.0, 0.0, 0.0, false, distKm <= LocalEruptionRadiusKm, 0.35, 0u});
    }

    for (size_t i = 0; i < world.air.storms.size(); ++i) {
        const auto& sc = world.air.storms[i];
        const double liveWind = sc.maxWind * std::clamp(sc.intensity, 0.0, 1.0);
        const bool majorHurr = sc.kind == weather::StormKind::Hurricane && liveWind >= MajorHurricaneMinWindMs;
        if (!majorHurr && !(sc.intensity >= 0.45 && liveWind >= 25.0)) continue;
        const geometry::Vec3 src = unitOrDefault(sc.center);
        const double ang = greatCircleAngle(obs, src);
        const double distM = ang * geometry::PlanetRadius;
        const uint64_t sid = sc.seed != 0 ? sc.seed : (uint64_t(i + 1) | (uint64_t(sc.kind) << 56));
        out.push_back({sid, ActiveGlobalEventKind::MajorStorm, src, ang, distM * 0.001, liveWind,
                       sc.radiusMax * 0.001, 0.0, false, distM <= std::max(sc.radiusOuter, 250'000.0),
                       std::clamp(sc.intensity, 0.0, 1.0), uint8_t(sc.kind)});
    }

    auto rankOf = [](const ActiveGlobalEvent& e) -> int { return e.arrived ? 0 : (e.hasEta ? 1 : 2); };
    std::sort(out.begin(), out.end(), [&](const ActiveGlobalEvent& a, const ActiveGlobalEvent& b) {
        const int ra = rankOf(a), rb = rankOf(b);
        if (ra != rb) return ra < rb;
        if (ra == 1 && a.etaSeconds != b.etaSeconds) return a.etaSeconds < b.etaSeconds;
        if (a.distanceKm != b.distanceKm) return a.distanceKm < b.distanceKm;
        if (a.intensity != b.intensity) return a.intensity > b.intensity;
        if (a.kind != b.kind) return uint8_t(a.kind) < uint8_t(b.kind);
        return a.id < b.id;
    });
    return out;
}

std::vector<DeepTimeShock> planetDeepTimeShocks(const Planet& planet) {
    std::vector<DeepTimeShock> shocks;
    shocks.reserve(planet.events.events.size());
    for (const auto& ev : planet.events.events) shocks.push_back(toDeepTimeShock(ev));
    return shocks;
}

std::vector<DeepTimeShock> recentDeepTimeShocks(const Planet& planet, size_t maxCount) {
    std::vector<DeepTimeShock> shocks = planetDeepTimeShocks(planet);
    std::sort(shocks.begin(), shocks.end(), shockNewer);
    if (shocks.size() > maxCount) shocks.resize(maxCount);
    return shocks;
}

std::vector<DeepTimeShock> balancedDeepTimeShocks(const Planet& planet, size_t maxCount) {
    std::vector<DeepTimeShock> out;
    if (maxCount == 0 || planet.events.events.empty()) return out;
    constexpr size_t KindCount = 6;
    std::array<std::vector<DeepTimeShock>, KindCount> buckets;
    for (auto it = planet.events.events.rbegin(); it != planet.events.events.rend(); ++it) {
        const DeepTimeShock s = toDeepTimeShock(*it);
        buckets[std::min(size_t(s.kind), KindCount - 1)].push_back(s);
    }
    constexpr std::array<size_t, KindCount> PriorityOrder{0, 2, 1, 3, 5, 4}; // IMP, LIP, SUP, EQ, FLOOD, STRM
    std::array<size_t, KindCount> cursor{};
    out.reserve(std::min(maxCount, planet.events.events.size()));
    for (bool added = true; out.size() < maxCount && added;) {
        added = false;
        for (size_t k : PriorityOrder) {
            if (out.size() >= maxCount) break;
            if (cursor[k] < buckets[k].size()) {
                out.push_back(buckets[k][cursor[k]++]);
                added = true;
            }
        }
    }
    std::sort(out.begin(), out.end(), shockNewer);
    return out;
}

DeepTimeShock recordMegafloodShock(Planet& planet, double ageYears, geometry::Vec3 unitDir,
                                   double volumeM3, double peakDischargeM3S,
                                   double energyJoules, double radiusM) {
    return planet.events.recordMegafloodShock(ageYears, unitDir, volumeM3, peakDischargeM3S, energyJoules, radiusM);
}

} // namespace derivean::planet
