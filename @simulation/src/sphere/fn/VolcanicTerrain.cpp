#include "sphere/fn/VolcanicTerrain.hpp"

#include "sphere/fn/GeoEvents.hpp"
#include "sphere/fn/SphereQuery.hpp"

namespace derivean::sim {

void locateVolcanicVents(SpherePlanet& planet) {
    planet.volcanicVents.clear();
    if (!planet.tectonics.nucleated || !planet.grid) return;
    for (const GeoSite& site : extractGeoSites(planet))
        if (site.kind == GeoEventKind::Eruption) planet.volcanicVents.push_back({site});
    // The eruption stores a rock datum. Its live mouth adds flow deposits
    // when queried, so refreshing the datum must exclude those layers.
    for (VolcanicVent& vent : planet.volcanicVents) {
        auto& site = vent.site;
        const auto terrain = sampleSphereTerrain(planet, site.unitDir);
        const auto& deposit = terrain.volcanicDeposit;
        site.ventElevationM = terrain.ground - deposit.lavaM - deposit.pyroclastM + deposit.iceMeltM;
        site.submarine = sphereWaterSurface(terrain) > terrain.ground;
    }
}

} // namespace derivean::sim
