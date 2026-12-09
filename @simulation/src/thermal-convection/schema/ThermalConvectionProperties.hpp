#pragma once

namespace derivean::simulation::thermalConvection {

struct ThermalConvectionProperties {
    double volumetricThermalExpansionPerKelvin;
    double meltDynamicViscosityPascalSeconds;
    double maximumMobileSolidFraction;
};

} // namespace derivean::simulation::thermalConvection
