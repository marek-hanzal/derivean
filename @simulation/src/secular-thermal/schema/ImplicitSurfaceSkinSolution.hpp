#pragma once

namespace derivean::simulation::secularThermal {

// Result of the backward-Euler implicit radiative surface-skin (and optional coupled crust) solver for one cell.
struct ImplicitSurfaceSkinSolution {
    bool converged = false;
    double surfaceTemperatureKelvin = 0.0;
    double surfaceTemperatureDeltaKelvin = 0.0;
    double geothermalHeatFluxWattsPerSquareMeter = 0.0;
    double mantleToCrustHeatFluxWattsPerSquareMeter = 0.0;
    // Exact cancellation-free crust storage delta H_c(T_c') - (H_c0 + P_c * dt) [J/m^2]; zero on bare mantle.
    double crustNetConductiveEnergyJoulesPerSquareMeter = 0.0;
    double crustMeanTemperatureKelvin = 0.0;
    double outgoingLongwaveFluxWattsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::secularThermal
