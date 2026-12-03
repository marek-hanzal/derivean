#include "volcanism/fn/VolcanicTerrain.hpp"

#include "seismology/fn/GeoEvents.hpp"
#include "sphere/fn/SphereQuery.hpp"

namespace derivean::volcanism {

void locateVolcanicVents(planet::Planet& planet) {
    planet.volcanism.vents.clear();
    if (!planet.tectonics.nucleated || !planet.grid) return;
    for (const seismology::GeoSite& site : seismology::extractGeoSites(planet))
        if (site.kind == seismology::GeoEventKind::Eruption) planet.volcanism.vents.push_back({site});
    // The eruption stores a rock datum. Its live mouth adds flow deposits
    // when queried, so refreshing the datum must exclude those layers.
    for (VolcanicVent& vent : planet.volcanism.vents) {
        auto& site = vent.site;
        const auto terrain = sim::sampleSphereTerrain(planet, site.unitDir);
        const auto& deposit = terrain.volcanicDeposit;
        site.ventElevationM = terrain.ground - deposit.lavaM - deposit.pyroclastM + deposit.iceMeltM;
        site.submarine = sim::sphereWaterSurface(terrain) > terrain.ground;
    }
}

} // namespace derivean::volcanism
