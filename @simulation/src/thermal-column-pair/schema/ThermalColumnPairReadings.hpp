#pragma once

#include "thermal-column-pair/schema/ThermalColumnReadings.hpp"

namespace derivean::simulation::thermalColumnPair {

struct ThermalColumnPairReadings {
    ThermalColumnReadings first;
    ThermalColumnReadings second;
    double firstToSecondJoulesPerSquareMeter;
    double energyResidualJoulesPerSquareMeter;
};

} // namespace derivean::simulation::thermalColumnPair
