#pragma once

#include "sphere/type/GeoEvents.hpp"
#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <vector>

namespace derivean::sim {

// Extracts well-spaced active subduction/fault seismic zones and volcanic arc/rift vents from SpherePlanet.
std::vector<GeoSite> extractGeoSites(const SpherePlanet& planet);

// Evaluates all deterministically active earthquakes (Gutenberg & Richter 1944; Kanamori 1977) and
// volcanic eruptions (Newhall & Self 1982 VEI) at `calendarSeconds`. Pure and time-jump invariant.
std::vector<GeoEvent> activeGeoEvents(const SpherePlanet& planet, const std::vector<GeoSite>& sites,
                                      double calendarSeconds);

// Sources whose ocean waves can still be in flight, independent of earthquake display duration.
std::vector<GeoEvent> recentTsunamiSources(const SpherePlanet& planet, const std::vector<GeoSite>& sites,
                                           double calendarSeconds, double historySeconds);

// Injects volcanic ash plumes from active eruptions directly into SpectralAir::dust for global wind advection & washout.
void injectVolcanicAsh(SpectralAir& air, const SpherePlanet& planet, const std::vector<GeoEvent>& events, double dt);

// Computes active global counts and nearest earthquake / volcanic eruption distance (km) relative to `unitDir`.
GeoEventSummary summarizeGeoEvents(const std::vector<GeoEvent>& events, Vec3 unitDir);

// Computes local peak ground acceleration (Joyner & Boore 1981 GMPE) and normalized shake intensity at `unitDir`.
SeismicShaking seismicShakingAt(const std::vector<GeoEvent>& events, Vec3 unitDir, double calendarSeconds);

// Computes Plinian eruption column height & umbrella radius from VEI (Mastin et al. 2009).
PlinianColumn plinianColumnOf(const GeoEvent& eruption);

} // namespace derivean::sim
