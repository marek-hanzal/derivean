#include "planet/fn/PlanetEvolution.hpp"

#include "chronology/constant/Timeline.hpp"
#include "glaciology/fn/StepGlaciology.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/type/Planet.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::planet {

double updateContinentalIceSheets(Planet& planet, double dtMyr, bool localSurface, core::Workers* workers) {
    if (!planet.grid || planet.topography.elevation.size() != size_t(planet.grid->cells)) return 0.0;
    // Couple high-latitude Milankovitch 65°N summer-solstice insolation anomaly (Berger 1978;
    // Laskar et al. 2004) into continental ice-sheet ablation/accumulation forcing.
    const double mil65N = planet.state.milankovitch65NAnomalyWm2;
    std::vector<float> shiftedTemp;
    std::span<const float> tempSpan = planet.climate.temperature;
    if (mil65N != 0.0 && tempSpan.size() == size_t(planet.grid->cells)) {
        shiftedTemp.resize(tempSpan.size());
        const double polarShiftK = std::clamp(0.05 * mil65N, -4.0, 4.0);
        for (size_t i = 0; i < tempSpan.size(); ++i) {
            const double latWeight = std::abs(planet.grid->centre[i].z);
            shiftedTemp[i] = float(double(tempSpan[i]) + polarShiftK * latWeight);
        }
        tempSpan = shiftedTemp;
    }
    const double orbitalSurfaceShiftK = std::clamp(0.03 * mil65N, -2.5, 2.5);
    glaciology::GlaciologyContext ctx{
        .grid = *planet.grid,
        .elevation = planet.topography.elevation,
        .mantleTemp = planet.mantleTemp,
        .geotherm = planet.crust.geotherm,
        .precipitation = planet.climate.precipitation,
        .temperature = tempSpan,
        .ocean = planet.ocean,
        .freshwaterLevel = planet.hydrology.freshwaterLevel,
        .freshwaterCellM3 = planet.hydrology.freshwaterCellM3,
        .freshwaterVolumeM3 = &planet.hydrology.freshwaterVolume,
        .ice = planet.ice,
        .iceSheetWaterM3 = planet.ledger.iceSheetWater,
        .co2Bar = planet.state.co2Bar,
        .oxygenBar = planet.state.oxygenBar,
        .surfacePressurePa = planet.state.surfacePressurePa,
        .surfaceKelvin = planet.climate.surfaceKelvin + orbitalSurfaceShiftK,
        .tropopauseKelvin = planetTropopauseKelvin(planet),
        .surfaceThermalResponse = planet.state.surfaceThermalResponse,
        .mantlePotentialKelvin = planet.state.mantlePotentialKelvin,
        .localSurface = localSurface,
    };
    return glaciology::stepGlaciology(ctx, dtMyr * chronology::Myr, workers);
}

} // namespace derivean::planet
