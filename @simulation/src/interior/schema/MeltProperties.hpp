#pragma once

namespace derivean::simulation::interior {

struct MeltProperties {
    double pressurePascals;
    double isothermalBulkModulusPascals;
    double pressureDerivativePascalsPerKelvin;
    double adiabaticBulkModulusPascals;
    double heatCapacityJoulesPerKilogramKelvin;
    double thermalExpansionPerKelvin;
};

} // namespace derivean::simulation::interior
