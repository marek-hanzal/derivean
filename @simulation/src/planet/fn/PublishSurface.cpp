#include "planet/fn/PlanetInternal.hpp"

#include "hydrology/fn/RiverWater.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include "volcanism/fn/VolcanicTerrain.hpp"
#include "weather/fn/Climate.hpp"

namespace derivean::planet {

void publishSurfaceInternal(Planet& planet, core::Workers* workers) {
    hydrology::drainRivers(planet);
    if (planet.ocean.marineCellM3.empty()) ocean::solveSeaLevel(planet);
    else ocean::publishMarineGeometry(planet);
    weather::updateMeanRain(planet, workers);
    hydrology::erodeSurface(planet, 0.0);
    // Circulation and mapped climate use the same heads that the player reads.
    // Authoritative crustal geotherm/digFloor are owned exclusively by runGeologicalStep
    // so publishSurface never mutates geological state read by future evolution steps.
    weather::finalizeClimate(planet, nullptr, workers);
    volcanism::locateVolcanicVents(planet);
    if (planet.ocean.surfaceWater > 0.0 && planet.landform && !planet.ocean.marineCellM3.empty()) {
        hydrology::RiverFunding riverFunding;
        hydrology::erodeSurface(planet, 0.0, {}, &riverFunding);
        hydrology::fillRivers(planet, riverFunding, 1.0, workers);
        if (planet.riverWater) ocean::publishMarineGeometry(planet, true);
    }
}

void publishPlanetSurface(Planet& planet, core::Workers* workers) {
    profile::StepProfile* prof = profile::activeProfile();
    profile::ScopedTimer timer(prof ? &prof->publishSurfaceUs : nullptr);
    publishSurfaceInternal(planet, workers);
}

} // namespace derivean::planet
