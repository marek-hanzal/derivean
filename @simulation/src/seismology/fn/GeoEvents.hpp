#pragma once

#include "planet/type/Planet.hpp"
#include "seismology/type/GeoEvents.hpp"

#include <vector>

namespace derivean::seismology {

// Extracts well-spaced active subduction/fault seismic zones and volcanic arc/rift vents from planet::Planet.
std::vector<GeoSite> extractGeoSites(const planet::Planet& planet);

// Evaluates all deterministically active earthquakes and chamber-fed volcanic eruptions.
std::vector<GeoEvent> activeGeoEvents(const planet::Planet& planet, const std::vector<GeoSite>& sites,
                                      double calendarSeconds);

// Sources whose ocean waves can still be in flight, independent of earthquake display duration.
std::vector<GeoEvent> recentTsunamiSources(const planet::Planet& planet, const std::vector<GeoSite>& sites,
                                           double calendarSeconds, double historySeconds);

// Computes active global counts and nearest earthquake / volcanic eruption distance (km) relative to `unitDir`.
GeoEventSummary summarizeGeoEvents(const std::vector<GeoEvent>& events, geometry::Vec3 unitDir);

// Computes local peak ground acceleration (Joyner & Boore 1981 GMPE) and normalized shake intensity at `unitDir`.
SeismicShaking seismicShakingAt(const std::vector<GeoEvent>& events, geometry::Vec3 unitDir, double calendarSeconds);

} // namespace derivean::seismology
