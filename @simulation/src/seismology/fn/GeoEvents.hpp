#pragma once

#include "grid/type/IcoGrid.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "seismology/type/GeoEvents.hpp"
#include "tectonics/type/CrustState.hpp"

#include <cstdint>
#include <vector>

namespace derivean::seismology {

inline constexpr double SeismicShearWaveKmS = 3.5;    // crustal S-wave arrival speed (km/s)
inline constexpr double SeismicMaxFeltDistKm = 650.0; // authoritative Joyner-Boore felt shaking horizon (km)

struct SeismicSiteInput {
    const grid::IcoGrid* grid{};
    const rheology::LidState& lid;
    const tectonics::CrustState& crust;
    const ocean::OceanState& ocean;
    bool nucleated{};
};

// Extracts well-spaced active subduction/fault seismic zones.
std::vector<GeoSite> extractSeismicSites(const SeismicSiteInput& input);

// Evaluates all deterministically active earthquakes.
std::vector<GeoEvent> activeEarthquakes(uint64_t seed, const std::vector<GeoSite>& sites,
                                        double calendarSeconds);

// Sources whose ocean waves can still be in flight, independent of earthquake display duration.
std::vector<GeoEvent> recentTsunamiSources(uint64_t seed, const std::vector<GeoSite>& sites,
                                           double calendarSeconds, double historySeconds);

// Computes active global counts and nearest earthquake / volcanic eruption distance (km) relative to `unitDir`.
GeoEventSummary summarizeGeoEvents(const std::vector<GeoEvent>& events, geometry::Vec3 unitDir);

// Evaluates authoritative S-wave receiver eligibility, ETA, and arrival state for a single earthquake at `unitDir`.
[[nodiscard]] SeismicArrival querySeismicArrival(const GeoEvent& ev, geometry::Vec3 unitDir, double calendarSeconds);

// Computes local peak ground acceleration (Joyner & Boore 1981 GMPE) and normalized shake intensity at `unitDir`.
SeismicShaking seismicShakingAt(const std::vector<GeoEvent>& events, geometry::Vec3 unitDir, double calendarSeconds);

} // namespace derivean::seismology
