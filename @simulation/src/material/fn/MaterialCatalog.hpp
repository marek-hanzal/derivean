#pragma once

#include "material/type/MaterialIdentifier.hpp"
#include "material/type/MaterialProperties.hpp"

namespace derivean::simulation::material {

MaterialProperties getMaterialProperties(MaterialIdentifier materialIdentifier) noexcept;

// Vogel-Fulcher-Tammann silicate melt viscosity model (Giordano, Russell & Dingwell 2008).
double computeSilicateMeltViscosityPascalSeconds(double temperatureKelvin) noexcept;

double computeMaterialDensityKilogramsPerCubicMeter(
    MaterialIdentifier materialIdentifier,
    double temperatureKelvin
) noexcept;

} // namespace derivean::simulation::material
