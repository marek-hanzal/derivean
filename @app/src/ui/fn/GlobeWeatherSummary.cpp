// Cohesive live global weather & geodynamic atlas scanner, storm/quake/volcano/bolide classifier, and 3D globe pin extractor (~445 lines).
#include "ui/fn/GlobeWeatherSummary.hpp"
#include "weather/fn/StormSystems.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::app {
namespace {

constexpr double kPi = 3.14159265358979323846;

// NOAA National Hurricane Center Saffir-Simpson Hurricane Wind Scale (Schott et al. 2012, sustained 1-min winds in m/s).
int saffirSimpsonCat(double windMs) {
    if (windMs >= 70.0) return 5;
    if (windMs >= 58.0) return 4;
    if (windMs >= 50.0) return 3;
    if (windMs >= 43.0) return 2;
    if (windMs >= 33.0) return 1;
    return 0;
}

double unitDot(const derivean::geometry::Vec3& a, const derivean::geometry::Vec3& b) {
    return std::clamp(a.x * b.x + a.y * b.y + a.z * b.z, -1.0, 1.0);
}

int kindPriority(WeatherMarkerKind k) {
    switch (k) {
        case WeatherMarkerKind::Tornado:      return 0;
        case WeatherMarkerKind::Impact:       return 1;
        case WeatherMarkerKind::Volcano:      return 2;
        case WeatherMarkerKind::Earthquake:   return 3;
        case WeatherMarkerKind::Hurricane:    return 4;
        case WeatherMarkerKind::Supercell:    return 5;
        case WeatherMarkerKind::Thunderstorm: return 6;
        case WeatherMarkerKind::Cyclone:      return 7;
        case WeatherMarkerKind::Blizzard:     return 8;
        case WeatherMarkerKind::HeavyRain:    return 9;
    }
    return 10;
}

void pushStormMarker(GlobalWeatherDigest& out, int kindCode, const derivean::geometry::Vec3& center,
                     double intensity, double maxWind, double rMaxKm, double rOuterKm,
                     const derivean::weather::SupercellTornado* tornado) {
    char pbuf[48], dbuf[64];
    const double liveWind = maxWind * std::clamp(intensity, 0.0, 1.0);
    WeatherMarker m{};
    m.center = center;
    m.intensity = float(intensity);
    m.metric = float(liveWind);
    m.radiusMaxKm = float(rMaxKm);
    m.radiusOuterKm = float(rOuterKm);
    out.maxWindMs = std::max(out.maxWindMs, float(liveWind));

    if (kindCode == 1) {
        ++out.hurricanes;
        const int cat = saffirSimpsonCat(liveWind);
        m.kind = WeatherMarkerKind::Hurricane;
        m.category = cat;
        if (cat > 0) {
            std::snprintf(pbuf, sizeof(pbuf), "HURR C%d %.0fm/s", cat, liveWind);
            std::snprintf(dbuf, sizeof(dbuf), "Cat %d · %.0f m/s", cat, liveWind);
        } else {
            std::snprintf(pbuf, sizeof(pbuf), "TROP %.0fm/s", liveWind);
            std::snprintf(dbuf, sizeof(dbuf), "Trop Storm · %.0f m/s", liveWind);
        }
        m.badge = "HURR";
        m.pinLabel = pbuf;
        m.detail = dbuf;
    } else if (kindCode == 2) {
        ++out.cyclones;
        m.kind = WeatherMarkerKind::Cyclone;
        std::snprintf(pbuf, sizeof(pbuf), "CYCLONE %.0fm/s", liveWind);
        std::snprintf(dbuf, sizeof(dbuf), "Cyclone · %.0f m/s", liveWind);
        m.badge = "CYCL";
        m.pinLabel = pbuf;
        m.detail = dbuf;
    } else if (tornado && tornado->active && tornado->strength > 0.04) {
        ++out.tornadoes;
        m.kind = WeatherMarkerKind::Tornado;
        m.center = tornado->unitPos;
        m.category = tornado->touchdown > 0.35 ? 1 : 0;
        m.intensity = float(std::max(intensity, tornado->strength));
        std::snprintf(pbuf, sizeof(pbuf), m.category ? "TORNADO LIVE" : "TORNADO FUNNEL");
        std::snprintf(dbuf, sizeof(dbuf), m.category ? "Touchdown · %.0f m/s" : "Funnel · %.0f m/s", liveWind);
        m.badge = "TORN";
        m.pinLabel = pbuf;
        m.detail = dbuf;
    } else {
        ++out.supercells;
        m.kind = WeatherMarkerKind::Supercell;
        std::snprintf(pbuf, sizeof(pbuf), "SUPERCELL %.0fm/s", liveWind);
        std::snprintf(dbuf, sizeof(dbuf), "Supercell · %.0f m/s", liveWind);
        m.badge = "SUPR";
        m.pinLabel = pbuf;
        m.detail = dbuf;
    }
    out.markers.push_back(std::move(m));
}

struct HotspotCand {
    WeatherMarkerKind kind;
    derivean::geometry::Vec3 center;
    float score;
    float precipMmH;
    float windMs;
    float tempC;
};

} // namespace

DecodedWeatherPoint sampleGlobalWeatherPoint(const derivean::GlobalWeatherMap& wx, derivean::geometry::Vec3 dir) {
    DecodedWeatherPoint out{};
    if (!std::isfinite(dir.x) || !std::isfinite(dir.y) || !std::isfinite(dir.z)) return out;
    if (wx.width <= 0 || wx.height <= 0 || wx.data.size() < size_t(wx.width) * size_t(wx.height) * 4u) return out;
    const double lon = std::atan2(dir.y, dir.x);
    const double lat = std::asin(std::clamp(dir.z, -1.0, 1.0));
    double u = (lon + kPi) / (2.0 * kPi);
    u -= std::floor(u);
    const double v = std::clamp((kPi * 0.5 - lat) / kPi, 0.008, 0.992);
    const int x = std::clamp(int(std::floor(u * wx.width)), 0, wx.width - 1);
    const int yTop = std::clamp(int(std::floor(v * 0.5 * wx.height)), 0, wx.height - 1);
    const int yBot = std::clamp(int(std::floor((0.5 + v * 0.5) * wx.height)), 0, wx.height - 1);
    const size_t oTop = (size_t(yTop) * size_t(wx.width) + size_t(x)) * 4u;
    const size_t oBot = (size_t(yBot) * size_t(wx.width) + size_t(x)) * 4u;
    out.cloud = float(wx.data[oTop + 0]) / 255.0f;
    const float pSq = float(wx.data[oTop + 1]) / 255.0f;
    out.precipMmH = pSq * pSq * 24.0f;
    out.presHpa = (930.0f + (float(wx.data[oTop + 2]) / 255.0f) * 120.0f) * wx.pressureScale;
    out.rh = float(wx.data[oTop + 3]) / 255.0f;
    const float wE = (float(wx.data[oBot + 0]) / 255.0f - 0.5f) * 130.0f;
    const float wN = (float(wx.data[oBot + 1]) / 255.0f - 0.5f) * 130.0f;
    out.windMs = std::hypot(wE, wN);
    out.tempC = ((float(wx.data[oBot + 2]) / 255.0f) * 90.0f - 45.0f) * wx.temperatureScale;
    return out;
}

GlobalWeatherDigest analyzeGlobalWeather(const derivean::GlobalWeatherMap& wx,
                                         const std::vector<derivean::weather::StormCell>* storms,
                                         double calendarSeconds,
                                         const std::vector<derivean::seismology::GeoEvent>* activeEvents,
                                         const std::vector<derivean::impacts::ImpactEvent>* activeImpacts) {
    GlobalWeatherDigest out{};

    // 1. Authoritative named storm cells (Hurricanes, Supercells + live Tornadoes, Extratropical Cyclones).
    if (storms && !storms->empty()) {
        for (const auto& sc : *storms) {
            if (sc.intensity < 0.18) continue;
            const int kindCode = sc.kind == derivean::weather::StormKind::Hurricane ? 1
                               : sc.kind == derivean::weather::StormKind::Extratropical ? 2 : 3;
            derivean::weather::SupercellTornado torn{};
            const derivean::weather::SupercellTornado* tornPtr = nullptr;
            if (kindCode == 3) {
                torn = derivean::weather::sampleSupercellTornado(sc, calendarSeconds);
                tornPtr = &torn;
            }
            pushStormMarker(out, kindCode, sc.center, sc.intensity, sc.maxWind,
                            sc.radiusMax * 0.001, sc.radiusOuter * 0.001, tornPtr);
        }
    } else {
        for (const auto& st : wx.storms) {
            pushStormMarker(out, st.kind, {st.center[0], st.center[1], st.center[2]},
                            st.intensity, st.maxWind, st.radiusMaxKm, st.radiusOuterKm, nullptr);
        }
    }

    // 1b. Live tectonic earthquakes (EQ / TSUNAMI) & volcanic eruptions (VOLC) from SphereWorld::activeEvents.
    if (activeEvents) {
        for (const auto& ev : *activeEvents) {
            char pbuf[48], dbuf[64];
            WeatherMarker m{};
            m.center = ev.unitDir;
            m.metric = float(ev.magnitude);
            if (ev.kind == derivean::seismology::GeoEventKind::Eruption) {
                ++out.eruptions;
                m.kind = WeatherMarkerKind::Volcano;
                m.category = int(std::round(ev.magnitude));
                m.intensity = float(std::clamp((ev.magnitude - 1.5) / 4.5, 0.30, 1.0));
                m.badge = "VOLC";
                std::snprintf(pbuf, sizeof(pbuf), "VOLC VEI %.0f", ev.magnitude);
                std::snprintf(dbuf, sizeof(dbuf), "Eruption · VEI %.1f", ev.magnitude);
            } else {
                ++out.earthquakes;
                m.kind = WeatherMarkerKind::Earthquake;
                m.category = ev.submarine ? 1 : 0;
                m.intensity = float(std::clamp((ev.magnitude - 5.0) / 4.0, 0.25, 1.0));
                m.badge = "EQ";
                const bool tsunami = ev.submarine && ev.magnitude >= 6.8;
                std::snprintf(pbuf, sizeof(pbuf), tsunami ? "TSUNAMI M%.1f" : "EQ M%.1f", ev.magnitude);
                std::snprintf(dbuf, sizeof(dbuf), ev.submarine ? "M%.1f · Subsea" : "M%.1f · Fault", ev.magnitude);
            }
            m.pinLabel = pbuf;
            m.detail = dbuf;
            out.markers.push_back(std::move(m));
        }
    }

    // 1c. Live atmospheric bolides, airbursts & ground/ocean impactors from SphereWorld::activeImpacts.
    if (activeImpacts) {
        for (const auto& imp : *activeImpacts) {
            ++out.impacts;
            char pbuf[48], dbuf[64];
            WeatherMarker m{};
            m.kind = WeatherMarkerKind::Impact;
            m.center = imp.unitDir;
            m.metric = float(imp.tntKilotons);
            m.intensity = float(std::clamp(0.35 + 0.22 * std::log10(std::max(1.0, imp.tntKilotons)), 0.35, 1.0));
            m.badge = "IMP";
            if (imp.tntKilotons >= 1000.0) {
                std::snprintf(pbuf, sizeof(pbuf), "IMPACT %.1f Mt", imp.tntKilotons * 0.001);
            } else {
                std::snprintf(pbuf, sizeof(pbuf), "BOLIDE %.0f kt", std::max(1.0, imp.tntKilotons));
            }
            if (imp.airburstAltM > 0.0) {
                std::snprintf(dbuf, sizeof(dbuf), "Airburst @ %.0f km", imp.airburstAltM * 0.001);
            } else if (imp.waterCavityM > 0.0) {
                std::snprintf(dbuf, sizeof(dbuf), "Water cavity %.1f km", imp.waterCavityM * 0.001);
            } else {
                std::snprintf(dbuf, sizeof(dbuf), "Crater %.1f km", imp.craterDiameterM * 0.001);
            }
            m.pinLabel = pbuf;
            m.detail = dbuf;
            out.markers.push_back(std::move(m));
        }
    }

    // 2. Scan the 256x128 stacked global weather atlas for area-weighted rain/snow/storm coverage & peak hotspots.
    const int w = wx.width;
    const int halfH = wx.height / 2;
    if (w > 0 && halfH > 0 && wx.data.size() >= size_t(w) * size_t(wx.height) * 4u) {
        out.minPresHpa = 1050.0f * wx.pressureScale;
        double areaSum = 0.0, rainArea = 0.0, snowArea = 0.0, stormArea = 0.0;
        std::vector<HotspotCand> cands;
        cands.reserve(64);

        for (int y = 0; y < halfH; ++y) {
            const double v = (double(y) + 0.5) / double(halfH);
            const double lat = kPi * 0.5 - v * kPi;
            const double cosLat = std::cos(lat);
            const double areaW = std::max(cosLat, 1e-4);
            const double sinLat = std::sin(lat);
            const int yBot = halfH + y;
            for (int x = 0; x < w; ++x) {
                const size_t oTop = (size_t(y) * size_t(w) + size_t(x)) * 4u;
                const size_t oBot = (size_t(yBot) * size_t(w) + size_t(x)) * 4u;
                const float pSq = float(wx.data[oTop + 1]) / 255.0f;
                const float precip = pSq * pSq * 24.0f;
                const float pres = (930.0f + (float(wx.data[oTop + 2]) / 255.0f) * 120.0f) * wx.pressureScale;
                const float wE = (float(wx.data[oBot + 0]) / 255.0f - 0.5f) * 130.0f;
                const float wN = (float(wx.data[oBot + 1]) / 255.0f - 0.5f) * 130.0f;
                const float wind = std::hypot(wE, wN);
                const float tempC = ((float(wx.data[oBot + 2]) / 255.0f) * 90.0f - 45.0f) * wx.temperatureScale;

                areaSum += areaW;
                out.maxWindMs = std::max(out.maxWindMs, wind);
                out.minPresHpa = std::min(out.minPresHpa, pres);

                const bool freezing = tempC < 1.0f;
                if (precip >= 0.30f && !freezing) rainArea += areaW;
                if (precip >= 0.20f && freezing) snowArea += areaW;
                if (precip >= 4.5f && tempC >= 3.0f) stormArea += areaW;

                // Sample hotspot candidates on a coarse 4x4 stride (~5.625 deg lon x 11.25 deg lat) to stay sub-ms.
                if ((x & 3) == 1 && (y & 3) == 1) {
                    const double u = (double(x) + 0.5) / double(w);
                    const double lon = u * 2.0 * kPi - kPi;
                    const derivean::geometry::Vec3 pos{cosLat * std::cos(lon), cosLat * std::sin(lon), sinLat};
                    if ((precip >= 3.8f && tempC >= 3.0f) || (precip >= 2.6f && wind >= 11.0f && tempC >= 4.0f)) {
                        cands.push_back({WeatherMarkerKind::Thunderstorm, pos, precip + wind * 0.15f, precip, wind, tempC});
                    } else if (precip >= 0.45f && freezing) {
                        cands.push_back({WeatherMarkerKind::Blizzard, pos, precip * 2.5f + wind * 0.22f, precip, wind, tempC});
                    } else if (precip >= 0.85f && !freezing) {
                        cands.push_back({WeatherMarkerKind::HeavyRain, pos, precip, precip, wind, tempC});
                    }
                }
            }
        }
        if (areaSum > 0.0) {
            out.rainPct = float(100.0 * rainArea / areaSum);
            out.snowPct = float(100.0 * snowArea / areaSum);
            out.stormPct = float(100.0 * stormArea / areaSum);
        }

        std::sort(cands.begin(), cands.end(), [](const HotspotCand& a, const HotspotCand& b) {
            if (kindPriority(a.kind) != kindPriority(b.kind)) return kindPriority(a.kind) < kindPriority(b.kind);
            return a.score > b.score;
        });

        constexpr double kMinSepCos = 0.966; // ~15 deg angular separation between distinct pins
        int addedTstorm = 0, addedRain = 0, addedSnow = 0;
        for (const auto& c : cands) {
            if (c.kind == WeatherMarkerKind::Thunderstorm && addedTstorm >= 3) continue;
            if (c.kind == WeatherMarkerKind::HeavyRain && addedRain >= 3) continue;
            if (c.kind == WeatherMarkerKind::Blizzard && addedSnow >= 2) continue;

            bool tooClose = false;
            for (const auto& existing : out.markers) {
                if (unitDot(existing.center, c.center) > kMinSepCos) { tooClose = true; break; }
            }
            if (tooClose) continue;

            char pbuf[48], dbuf[64];
            WeatherMarker m{};
            m.kind = c.kind;
            m.center = c.center;
            m.intensity = std::clamp(c.precipMmH / 16.0f, 0.2f, 1.0f);
            m.metric = c.precipMmH;
            m.tempC = c.tempC;
            if (c.kind == WeatherMarkerKind::Thunderstorm) {
                ++addedTstorm; ++out.thunderstorms;
                m.badge = "TSTR";
                std::snprintf(pbuf, sizeof(pbuf), "T-STORM %.0fmm", c.precipMmH);
                std::snprintf(dbuf, sizeof(dbuf), "Storm · %.1f mm/h", c.precipMmH);
            } else if (c.kind == WeatherMarkerKind::Blizzard) {
                ++addedSnow; ++out.snowZones;
                const bool severeBliz = c.windMs >= 12.0f || c.precipMmH >= 1.5f;
                m.badge = "SNOW";
                std::snprintf(pbuf, sizeof(pbuf), severeBliz ? "BLIZZARD %.0f°C" : "SNOW %.0f°C", c.tempC);
                std::snprintf(dbuf, sizeof(dbuf), severeBliz ? "Blizzard · %.0f°C" : "Snow · %.1f mm/h",
                              severeBliz ? c.tempC : c.precipMmH);
            } else {
                ++addedRain; ++out.rainZones;
                m.badge = "RAIN";
                std::snprintf(pbuf, sizeof(pbuf), "RAIN %.0fmm/h", c.precipMmH);
                std::snprintf(dbuf, sizeof(dbuf), "Rain · %.1f mm/h", c.precipMmH);
            }
            m.pinLabel = pbuf;
            m.detail = dbuf;
            out.markers.push_back(std::move(m));
        }
    }

    std::sort(out.markers.begin(), out.markers.end(), [](const WeatherMarker& a, const WeatherMarker& b) {
        if (kindPriority(a.kind) != kindPriority(b.kind)) return kindPriority(a.kind) < kindPriority(b.kind);
        return a.intensity > b.intensity;
    });
    if (out.markers.size() > 24u) out.markers.resize(24u);
    return out;
}

const char* classifyWeatherPhenomenon(const DecodedWeatherPoint& pt,
                                      const GlobalWeatherDigest& digest,
                                      const derivean::geometry::Vec3& dir,
                                      double radiusKm,
                                      const WeatherMarker** outNearest,
                                      double* outNearestKm) {
    const WeatherMarker* best = nullptr;
    double bestKm = 1e9;
    for (const auto& m : digest.markers) {
        const double km = std::acos(unitDot(dir, m.center)) * radiusKm;
        if (km < bestKm) {
            bestKm = km;
            best = &m;
        }
    }
    if (outNearest) *outNearest = best;
    if (outNearestKm) *outNearestKm = bestKm;

    if (best) {
        if (best->kind == WeatherMarkerKind::Impact && bestKm < 180.0) return "Bolide / Cosmic Impact";
        if (best->kind == WeatherMarkerKind::Volcano && bestKm < 160.0) return "Active Volcanic Eruption";
        if (best->kind == WeatherMarkerKind::Earthquake && bestKm < 140.0) {
            if (best->category && best->metric >= 6.8f) return "Submarine Quake / Tsunami";
            return best->category ? "Submarine Earthquake" : "Active Earthquake";
        }
        if (best->kind == WeatherMarkerKind::Tornado && bestKm < 55.0) return "Active Tornado";
        if (best->kind == WeatherMarkerKind::Tornado && bestKm < 220.0) return "Tornadic Supercell";
        if (best->kind == WeatherMarkerKind::Hurricane) {
            if (bestKm < std::max(double(best->radiusMaxKm) * 0.65, 25.0)) return "Hurricane Eye";
            if (bestKm < std::max(double(best->radiusMaxKm) * 2.2, 110.0)) return "Hurricane Eyewall";
            if (bestKm < std::max(double(best->radiusOuterKm), 420.0)) return "Hurricane Rainband";
        }
        if (best->kind == WeatherMarkerKind::Supercell && bestKm < 240.0) return "Supercell Storm";
        if (best->kind == WeatherMarkerKind::Cyclone && bestKm < std::max(double(best->radiusOuterKm) * 0.75, 550.0)
            && (pt.windMs >= 14.0f || pt.precipMmH >= 1.0f)) {
            return "Extratropical Cyclone";
        }
    }

    if (pt.precipMmH >= 8.0f && pt.tempC >= 3.5f) return "Severe Thunderstorm";
    if (pt.precipMmH >= 4.0f && pt.tempC >= 3.0f) return "Thunderstorm";
    if (pt.precipMmH >= 0.4f && pt.tempC < 1.0f) return pt.windMs >= 12.0f ? "Blizzard" : "Snowfall";
    if (pt.precipMmH >= 2.2f) return "Heavy Rain";
    if (pt.precipMmH >= 0.25f) return "Light Rain";
    if (pt.rh < 0.35f && pt.windMs >= 8.5f && pt.tempC >= 8.0f) return "Dust Storm";
    if (pt.windMs >= 17.0f) return "Strong Gale";
    if (pt.cloud >= 0.78f) return "Overcast";
    if (pt.cloud >= 0.36f) return "Partly Cloudy";
    return "Clear";
}

const char* weatherMarkerPinClass(WeatherMarkerKind kind) {
    switch (kind) {
        case WeatherMarkerKind::Tornado:      return "pin-tornado";
        case WeatherMarkerKind::Impact:       return "pin-imp";
        case WeatherMarkerKind::Volcano:      return "pin-volc";
        case WeatherMarkerKind::Earthquake:   return "pin-eq";
        case WeatherMarkerKind::Hurricane:    return "pin-hurr";
        case WeatherMarkerKind::Supercell:    return "pin-supercell";
        case WeatherMarkerKind::Thunderstorm: return "pin-tstorm";
        case WeatherMarkerKind::Cyclone:      return "pin-cyclone";
        case WeatherMarkerKind::Blizzard:     return "pin-snow";
        case WeatherMarkerKind::HeavyRain:    return "pin-rain";
    }
    return "pin-rain";
}

const char* weatherMarkerBadgeClass(WeatherMarkerKind kind) {
    switch (kind) {
        case WeatherMarkerKind::Tornado:      return "wx-b-tornado";
        case WeatherMarkerKind::Impact:       return "wx-b-imp";
        case WeatherMarkerKind::Volcano:      return "wx-b-volc";
        case WeatherMarkerKind::Earthquake:   return "wx-b-eq";
        case WeatherMarkerKind::Hurricane:    return "wx-b-hurr";
        case WeatherMarkerKind::Supercell:    return "wx-b-supercell";
        case WeatherMarkerKind::Thunderstorm: return "wx-b-tstorm";
        case WeatherMarkerKind::Cyclone:      return "wx-b-cyclone";
        case WeatherMarkerKind::Blizzard:     return "wx-b-snow";
        case WeatherMarkerKind::HeavyRain:    return "wx-b-rain";
    }
    return "wx-b-rain";
}

bool isSevereWeatherMarker(WeatherMarkerKind kind) {
    return kind == WeatherMarkerKind::Tornado
        || kind == WeatherMarkerKind::Impact
        || kind == WeatherMarkerKind::Volcano
        || kind == WeatherMarkerKind::Earthquake
        || kind == WeatherMarkerKind::Hurricane
        || kind == WeatherMarkerKind::Supercell
        || kind == WeatherMarkerKind::Cyclone;
}

GlobalWeatherDigest analyzeGlobalWeather(const derivean::GlobalWeatherMap& wx,
                                         const derivean::sim::SphereWorld* sphereWorld,
                                         double calendarSeconds) {
    return analyzeGlobalWeather(
        wx,
        sphereWorld ? &sphereWorld->air.storms : nullptr,
        calendarSeconds,
        sphereWorld ? &sphereWorld->activeEvents : nullptr,
        sphereWorld ? &sphereWorld->activeImpacts : nullptr);
}

} // namespace derivean::app
