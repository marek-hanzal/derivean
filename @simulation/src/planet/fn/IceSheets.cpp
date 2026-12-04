#include "planet/fn/PlanetEvolution.hpp"

#include "chronology/constant/Timeline.hpp"
#include "glaciology/fn/StepGlaciology.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/type/Planet.hpp"

namespace derivean::planet {

double updateContinentalIceSheets(Planet& planet, double dtMyr, bool localSurface, core::Workers* workers) {
    if (!planet.grid || planet.topography.elevation.size() != size_t(planet.grid->cells)) return 0.0;
    glaciology::GlaciologyContext ctx{
        .grid = *planet.grid,
        .elevation = planet.topography.elevation,
        .mantleTemp = planet.mantleTemp,
        .geotherm = planet.crust.geotherm,
        .precipitation = planet.climate.precipitation,
        .temperature = planet.climate.temperature,
        .ocean = planet.ocean,
        .freshwaterLevel = planet.hydrology.freshwaterLevel,
        .freshwaterCellM3 = planet.hydrology.freshwaterCellM3,
        .freshwaterVolumeM3 = planet.hydrology.freshwaterVolume,
        .ice = planet.ice,
        .iceSheetWaterM3 = planet.ledger.iceSheetWater,
        .co2Bar = planet.state.co2Bar,
        .oxygenBar = planet.state.oxygenBar,
        .surfacePressurePa = planet.state.surfacePressurePa,
        .surfaceKelvin = planet.climate.surfaceKelvin,
        .tropopauseKelvin = planetTropopauseKelvin(planet),
        .surfaceThermalResponse = planet.state.surfaceThermalResponse,
        .mantlePotentialKelvin = planet.state.mantlePotentialKelvin,
        .localSurface = localSurface,
    };
    return glaciology::stepGlaciology(ctx, dtMyr * chronology::Myr, workers);
}

} // namespace derivean::planet
