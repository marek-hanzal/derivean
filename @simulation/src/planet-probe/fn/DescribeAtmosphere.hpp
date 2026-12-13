#pragma once

#include "atmosphere/fn/ExchangeTotals.hpp"
#include "planet-probe/fn/DescribeNamedAmounts.hpp"
#include "planet-probe/fn/VaporColumn.hpp"

#include <nlohmann/json.hpp>

#include <numeric>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeAtmosphereColumn(const atmosphere::AtmosphereColumn& column,
                                                             double areaSquareMeters) {
    const auto& momentum = column.momentumKilogramMetersPerSecond;
    const double vaporMoles = silicateVaporKilograms(column) / atmosphere::vaporKilogramsPerMole;
    const double totalMoles = std::accumulate(column.gasMoles.begin(), column.gasMoles.end(), 0.) + vaporMoles;
    if (!(totalMoles > 0. && areaSquareMeters > 0.)) {
        return nullptr;
    }
    const double pressurePerMole = column.surfacePressurePascals / totalMoles;
    auto pressures = column.gasMoles;
    for (double& value : pressures) {
        value *= pressurePerMole;
    }
    return {
        {"contactTemperatureKelvin", column.contactTemperatureKelvin},
        {"surfacePressurePascals", column.surfacePressurePascals},
        {"vaporPressurePascals", vaporMoles * pressurePerMole},
        {"extrapolatedVaporPressure", extrapolatedVaporPressure(column.contactTemperatureKelvin)},
        {"partialPressuresPascals", describeNamedAmounts(atmosphere::gasNames, pressures)},
        {"gasMoles", describeNamedAmounts(atmosphere::gasNames, column.gasMoles)},
        {"vaporElementMassesKilograms", describeNamedAmounts(chemistry::elementNames, column.vaporElements)},
        {"silicateVaporKilogramsPerSquareMeter", silicateVaporKilogramsPerSquareMeter(column, areaSquareMeters)},
        {"gasEnthalpyJoules", column.gasEnthalpyJoules},
        {"dissolvedCorrectionChangeJoules", column.dissolvedCorrectionChangeJoules},
        {"energyFromRockJoules", column.energyFromRockJoules},
        {"massFromRockKilograms", column.massFromRockKilograms},
        {"energyResidualJoules", column.energyResidualJoules},
        {"momentumKilogramMetersPerSecond", {momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ}},
    };
}

[[nodiscard]] inline nlohmann::json describeAtmosphere(const atmosphere::InitialAtmosphere& gas) {
    return {
        {"initialStateOnly", true},
        {"massKilograms", std::accumulate(gas.elements.begin(), gas.elements.end(), 0.)},
        {"elementMassesKilograms", describeNamedAmounts(chemistry::elementNames, gas.elements)},
        {"surfacePressurePascals", gas.surfacePressurePascals},
        {"partialPressuresPascals", describeNamedAmounts(atmosphere::gasNames, gas.partialPressuresPascals)},
        {"vaporPressurePascals", gas.vaporPressurePascals},
        {"meanMolarMassKilogramsPerMole", gas.meanMolarMassKilogramsPerMole},
        {"equilibrationTemperatureKelvin", gas.equilibrationTemperatureKelvin},
        {"oxygenFugacityOffsetLog10", gas.oxygenFugacityOffsetLog10},
        {"energyFromRockJoules", atmosphere::energyFromRockJoules(gas)},
        {"massFromRockKilograms", atmosphere::massFromRockKilograms(gas)},
    };
}

} // namespace derivean::simulation::planet
