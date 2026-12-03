#pragma once

#include "game/type/Frame.hpp"
#include "sphere/type/SphereWorld.hpp"

#include <string>
#include <vector>

namespace derivean::app {

enum class WeatherMarkerKind : uint8_t {
    Tornado = 0,
    Impact,
    Volcano,
    Earthquake,
    Hurricane,
    Supercell,
    Thunderstorm,
    Cyclone,
    Blizzard,
    HeavyRain,
};

struct DecodedWeatherPoint {
    float cloud{};
    float precipMmH{};
    float presHpa{1013.0f};
    float rh{};
    float windMs{};
    float tempC{15.0f};
};

struct WeatherMarker {
    WeatherMarkerKind kind{WeatherMarkerKind::HeavyRain};
    derivean::geometry::Vec3 center{};
    float intensity{};
    float metric{};      // wind (m/s) for storms, or precip (mm/h) for rain/t-storm/snow
    float radiusMaxKm{};
    float radiusOuterKm{};
    float tempC{15.0f};
    int category{};      // Saffir-Simpson 1..5 for hurricanes; 1 = touchdown for tornado
    std::string pinLabel;
    std::string badge;
    std::string detail;
};

struct GlobalWeatherDigest {
    int hurricanes{};
    int tornadoes{};
    int supercells{};
    int cyclones{};
    int earthquakes{};
    int eruptions{};
    int impacts{};
    int thunderstorms{};
    int rainZones{};
    int snowZones{};
    float rainPct{};
    float snowPct{};
    float stormPct{};
    float maxWindMs{};
    float minPresHpa{1013.0f};
    std::vector<WeatherMarker> markers;
};

// Decodes cloud, precipitation, pressure, humidity, wind speed, and temperature at a unit ECEF direction.
[[nodiscard]] DecodedWeatherPoint sampleGlobalWeatherPoint(const derivean::GlobalWeatherMap& wx,
                                                           derivean::geometry::Vec3 dir);

// Scans the live GlobalWeatherMap atlas, authoritative storm cells (including active supercell
// tornadoes), and live tectonic/volcanic GeoEvents to build planet-wide coverage metrics and markers.
[[nodiscard]] GlobalWeatherDigest analyzeGlobalWeather(const derivean::GlobalWeatherMap& wx,
                                                       const std::vector<derivean::weather::StormCell>* storms,
                                                       double calendarSeconds,
                                                       const std::vector<derivean::seismology::GeoEvent>* activeEvents = nullptr,
                                                       const std::vector<derivean::impacts::ImpactEvent>* activeImpacts = nullptr);

[[nodiscard]] GlobalWeatherDigest analyzeGlobalWeather(const derivean::GlobalWeatherMap& wx,
                                                       const derivean::sim::SphereWorld* sphereWorld,
                                                       double calendarSeconds);

// Classifies the exact weather phenomenon at `dir` and locates the nearest live storm/weather system.
[[nodiscard]] const char* classifyWeatherPhenomenon(const DecodedWeatherPoint& pt,
                                                    const GlobalWeatherDigest& digest,
                                                    const derivean::geometry::Vec3& dir,
                                                    double radiusKm,
                                                    const WeatherMarker** outNearest,
                                                    double* outNearestKm);

[[nodiscard]] const char* weatherMarkerPinClass(WeatherMarkerKind kind);
[[nodiscard]] const char* weatherMarkerBadgeClass(WeatherMarkerKind kind);
[[nodiscard]] bool isSevereWeatherMarker(WeatherMarkerKind kind);

} // namespace derivean::app
