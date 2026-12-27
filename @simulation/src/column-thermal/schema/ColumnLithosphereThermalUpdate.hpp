#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"

namespace derivean::simulation::columnThermal {

struct ColumnLithosphereThermalUpdate {
    double lithosphereThicknessMeters = planetColumns::minimumLithosphereThicknessMeters;
    double cratonicKeelThicknessMeters = 0.0;
};

} // namespace derivean::simulation::columnThermal
