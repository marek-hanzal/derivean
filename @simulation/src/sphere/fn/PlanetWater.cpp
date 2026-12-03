#include "sphere/fn/PlanetWater.hpp"

#include "tectonics/fn/CrustWater.hpp"
#include "planet/type/Planet.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>

namespace derivean::sim {
namespace {

double uncondensedWaterResidual(const planet::Planet& planet) {
    return planet.ledger.waterInventory - rockWaterVolume(planet) - planet.ocean.surfaceWater
         - planet.ledger.iceSheetWater - planet.ledger.escapedWater;
}

} // namespace

double mantleWaterVolume(const planet::Planet& planet) {
    return planet.ledger.dissolvedWater + planet.ledger.trappedWater;
}

double magmaticWaterVolume(const planet::Planet& planet) {
    double water = 0.0;
    for (const auto& column : planet.crust.magmaticCrust)
        water += column.intrusion.water + column.lava.water + column.felsic.water;
    return water;
}

double rockWaterVolume(const planet::Planet& planet) {
    return mantleWaterVolume(planet) + planet.ledger.boundWater + planet.ledger.slabWater + planet.ledger.magmaticWater;
}

double vaporWaterVolume(const planet::Planet& planet) {
    const double residual = uncondensedWaterResidual(planet);
    // Queries and thermal predictors read complete reservoir ledgers. Some
    // geometry fixtures provide only the condensed stock without a ledger.
    assert((planet.ledger.waterInventory <= 0.0 || residual >= -1e-12 * planet.ledger.waterInventory) &&
           "surface and rock water exceed the planetary inventory");
    return std::max(0.0, residual);
}

double waterBudgetError(const planet::Planet& planet) {
    const double inventory = planet.ledger.waterInventory;
    const double bound = tectonics::boundCrustWaterVolume(planet);
    const double slabs = tectonics::slabWaterVolume(planet);
    const double magma = magmaticWaterVolume(planet);
    const double residual = uncondensedWaterResidual(planet);
    const double total = mantleWaterVolume(planet) + planet.ocean.surfaceWater + planet.ledger.iceSheetWater
                       + planet.ledger.escapedWater + bound + slabs + magma + std::max(0.0, residual);
    const double error = std::max({std::abs(total - inventory), -residual, std::abs(bound - planet.ledger.boundWater),
                                   std::abs(slabs - planet.ledger.slabWater), std::abs(magma - planet.ledger.magmaticWater)});
    return inventory > 0.0 ? error / inventory : error;
}

mantle::MantleWaterInput planetMantleWaterInput(const planet::Planet& planet) {
    return {
        .equilibratingMeltKgM2 = planet.state.equilibratingMeltKgM2,
        .dissolvedWaterVolume = planet.ledger.dissolvedWater,
        .trappedWaterVolume = planet.ledger.trappedWater,
        .surfacePressurePa = planet.state.surfacePressurePa,
        .lithosphereM = planet.state.lithosphereM,
        .magmaOceanClosed = planet.state.magmaOceanClosed,
    };
}

} // namespace derivean::sim
