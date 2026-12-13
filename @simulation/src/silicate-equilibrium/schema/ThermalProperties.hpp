#pragma once

namespace derivean::simulation::silicate {

struct ThermalProperties {
    double isobaricHeatCapacityJoulesPerKilogramKelvin{};
    double isochoricHeatCapacityJoulesPerKilogramKelvin{};
    double expansionPerKelvin{};
    double isothermalCompressibilityPerPascal{};
};

} // namespace derivean::simulation::silicate
