#pragma once

#include "astronomy/type/Instant.hpp"
#include "astronomy/type/Sky.hpp"
#include "impacts/type/Impacts.hpp"
#include "planet/type/Planet.hpp"
#include "seismology/type/GeoEvents.hpp"
#include "tsunami/type/Tsunami.hpp"
#include "volcanism/type/VolcanicFlow.hpp"
#include "weather/type/SpectralAir.hpp"

#include <vector>

namespace derivean::planet {

// Unified planetary world state: icosahedral dual Voronoi planet + pure spectral Y_lm atmosphere
// + S^2 astronomical Earth-Sun-Moon geometry + live seismic/volcanic geodynamics.
struct World {
    Planet planet;
    weather::SpectralAir air;
    astronomy::Instant instant;
    astronomy::Sky sky;
    std::vector<seismology::GeoSite> geoSites;
    std::vector<seismology::GeoEvent> activeEvents;
    std::vector<impacts::ImpactEvent> activeImpacts;
    std::vector<seismology::GeoEvent> visibleEruptions; // active columns and their short post-cutoff tails
    volcanism::VolcanicFlowState volcanicFlows;
    tsunami::TsunamiState tsunamis;
};

} // namespace derivean::planet
