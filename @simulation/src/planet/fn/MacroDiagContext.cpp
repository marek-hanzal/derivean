#include "planet/fn/MacroDiagContext.hpp"

#include "carbon/fn/Carbon.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/type/Planet.hpp"
#include "tectonics/fn/Crust.hpp"

namespace derivean::planet {

geomorphology::MacroDiagInput planetMacroDiagInput(const Planet& planet) {
    int dryVents = 0;
    for (const auto& v : planet.volcanism.vents) {
        if (!v.site.submarine) ++dryVents;
    }
    const auto cView = planetCarbonView(planet);
    return {
        .grid = planet.grid.get(),
        .crust = planet.crust,
        .lid = planet.lid,
        .tectonics = planet.tectonics,
        .topography = planet.topography,
        .ocean = planet.ocean,
        .freshwaterLevel = planet.hydrology.freshwaterLevel,
        .mantle = &planet.mantle,
        .lithosphereM = planet.state.lithosphereM,
        .ageYears = planet.time,
        .mantlePotentialKelvin = planet.state.mantlePotentialKelvin,
        .surfaceKelvin = planet.climate.surfaceKelvin,
        .co2Bar = planet.state.co2Bar,
        .ridgeMagmaKm3Yr = planet.state.ridgeMagmaKm3Yr,
        .arcMagmaKm3Yr = planet.state.arcMagmaKm3Yr,
        .plumeMagmaKm3Yr = planet.state.plumeMagmaKm3Yr,
        .activeVentCount = int(planet.volcanism.vents.size()),
        .dryVentCount = dryVents,
        .seismicSiteCount = int(planet.tectonics.underthrust.size()),
        .lastForceError = planet.tectonics.lastForceError,
        .lastSolveConverged = planet.tectonics.lastSolveConverged,
        .rockBudgetErr = tectonics::rockBudgetError(planetRockBudgetInput(planet)),
        .waterBudgetErr = waterBudgetError(planet),
        .carbonBudgetErr = carbon::carbonBudgetError(cView),
        .calciumBudgetErr = carbon::calciumBudgetError(cView),
    };
}

} // namespace derivean::planet
