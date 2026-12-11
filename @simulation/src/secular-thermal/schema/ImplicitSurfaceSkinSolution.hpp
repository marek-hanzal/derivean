#pragma once

namespace derivean::simulation::secularThermal {

// Result of the backward-Euler implicit radiative surface-skin (and optional coupled crust) solver for one cell.
struct ImplicitSurfaceSkinSolution {
    bool converged = false;
    double surfaceTemperatureKelvin = 0.0;
    double surfaceTemperatureDeltaKelvin = 0.0;
    double geothermalHeatFluxWattsPerSquareMeter = 0.0;
    double mantleToCrustHeatFluxWattsPerSquareMeter = 0.0;
    double crustMeanTemperatureKelvin = 0.0;
    double outgoingLongwaveFluxWattsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::secularThermal
