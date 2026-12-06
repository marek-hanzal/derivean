#pragma once

#include <string_view>

namespace derivean::simulation::material {

struct MaterialProperties {
    std::string_view displayName;
    double referenceTemperatureKelvin = 2200.0;
    double referenceDensityKilogramsPerCubicMeter = 2900.0;
    double thermalExpansionPerKelvin = 3.0e-5;
    double specificHeatCapacityJoulesPerKilogramKelvin = 1200.0;
    double solidusTemperatureKelvin = 1400.0;
    double liquidusTemperatureKelvin = 1750.0;
};

} // namespace derivean::simulation::material
