#pragma once

#include "seismology/type/GeoEvents.hpp"
#include "planet/type/Planet.hpp"

#include <vector>

namespace derivean::sim {

// Extracts well-spaced active subduction/fault seismic zones and volcanic arc/rift vents from SpherePlanet.
std::vector<seismology::GeoSite> extractGeoSites(const planet::Planet& planet);

// Evaluates all deterministically active earthquakes and chamber-fed volcanic eruptions.
std::vector<seismology::GeoEvent> activeGeoEvents(const planet::Planet& planet, const std::vector<seismology::GeoSite>& sites,
                                      double calendarSeconds);

// Sources whose ocean waves can still be in flight, independent of earthquake display duration.
std::vector<seismology::GeoEvent> recentTsunamiSources(const planet::Planet& planet, const std::vector<seismology::GeoSite>& sites,
                                           double calendarSeconds, double historySeconds);

// Computes active global counts and nearest earthquake / volcanic eruption distance (km) relative to `unitDir`.
seismology::GeoEventSummary summarizeGeoEvents(const std::vector<seismology::GeoEvent>& events, geometry::Vec3 unitDir);

// Computes local peak ground acceleration (Joyner & Boore 1981 GMPE) and normalized shake intensity at `unitDir`.
seismology::SeismicShaking seismicShakingAt(const std::vector<seismology::GeoEvent>& events, geometry::Vec3 unitDir, double calendarSeconds);

} // namespace derivean::sim
