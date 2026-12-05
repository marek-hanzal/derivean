#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/WorldSnapshot.hpp"

#include "astronomy/constant/Sky.hpp"
#include "channels/fn/RiverWater.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include "volcanism/fn/VolcanicTerrain.hpp"
#include "weather/fn/Climate.hpp"

namespace derivean::planet {

void publishSurfaceInternal(Planet& planet, core::Workers* workers, double dtSec) {
    { auto rctx = planetRiverWaterContext(planet); channels::drainRivers(rctx); }
    if (planet.ocean.marineCellM3.empty()) {
        ocean::solveSeaLevel({
            *planet.grid, planet.topography.elevation, planet.ocean,
            {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume},
            planet.riverWater ? planet.riverWater->volumeM3 : 0.0, planet.ledger.waterInventory,
            planet.crust.primordialMafic.empty() ? std::span<const double>(planet.crust.felsic) : std::span<const double>{}});
    } else {
        ocean::publishMarineGeometry(*planet.grid, planet.ocean);
    }
    { auto cctx = planetClimateContext(planet); weather::updateMeanRain(cctx, workers); }
    const bool hasMarineWater = planet.ocean.surfaceWater > 0.0 && !planet.ocean.marineCellM3.empty();
    hydrology::RiverFunding riverFunding;
    {
        auto hctx = planetHydrologyContext(planet);
        hydrology::erodeSurface(hctx, 0.0, {}, hasMarineWater ? &riverFunding : nullptr);
    }
    // TectonicGrid reserves its resolution-independent channel water budget upstream BEFORE
    // climate/circulation finalize and BEFORE CatchmentGrid runs (strict one-way MR-1 contract).
    if (hasMarineWater && riverFunding.reservedBudgetM3 > 0.0) {
        { auto rctx = planetRiverWaterContext(planet); channels::reserveRiverBudget(rctx, riverFunding); }
        if (planet.riverWater) {
            ocean::publishMarineGeometry(*planet.grid, planet.ocean, true);
            // Reconcile river routing & marine-outlet flags against the post-reservation sea level
            // so newly exposed dry coastal cells never retain a stale marine-outlet flag.
            auto hctx = planetHydrologyContext(planet);
            hydrology::erodeSurface(hctx, 0.0, {}, nullptr);
        }
    }
    // Circulation and mapped climate use the same upstream heads that the player and makeWorld read.
    // Authoritative crustal geotherm/digFloor are owned exclusively by runGeologicalStep
    // so publishSurface never mutates geological state read by future evolution steps.
    { auto cctx = planetClimateContext(planet); weather::finalizeClimate(cctx, nullptr, workers, dtSec); }
    { auto vctx = planetVolcanicVentContext(planet); volcanism::locateVolcanicVents(vctx); }
    // Downstream CatchmentGrid allocates fine river reaches strictly within the pre-owned
    // TectonicGrid budget without touching ocean or lake heads.
    if (hasMarineWater && planet.landform && planet.riverWater) {
        auto rctx = planetRiverWaterContext(planet);
        channels::fillRivers(rctx, riverFunding, 1.0, workers);
    }
    planet.publishedSurfaceAgeYears = planet.time;
}

void publishPlanetSurface(Planet& planet, core::Workers* workers, double dtSec) {
    profile::StepProfile* prof = profile::activeProfile();
    profile::ScopedTimer timer(prof ? &prof->publishSurfaceUs : nullptr);
    publishSurfaceInternal(planet, workers, dtSec);
}

void publishSurfaceForSeek(Planet& planet, bool geologyAdvanced, double elapsedYears,
                           bool exactHit, core::Workers* workers) {
    if (geologyAdvanced) {
        // Beyond ~1e5 yr (>2e5 ocean mixed-layer relaxation timescales), prior SST/salinity
        // memory decays below the 1e-5 solver tolerance; use exact equilibrium (dtSec=0) so
        // deep-time seeks match evolvePlanet bit-for-bit while short resumes preserve SST.
        constexpr double OceanEquilibriumYears = 1.0e5;
        const double dtSec = elapsedYears < OceanEquilibriumYears ? elapsedYears * astronomy::JulianYear : 0.0;
        publishPlanetSurface(planet, workers, dtSec);
    } else {
        if (exactHit) resetPlanetPendingYears(planet);
        syncPlanetRotationClock(planet);
        if (!hasPublishedSurface(planet)) publishPlanetSurface(planet, workers, 0.0);
    }
}

} // namespace derivean::planet
