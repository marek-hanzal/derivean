#pragma once

#include "gravity/constant/StandardGravity.hpp"

namespace derivean::simulation::secularThermal {

// Inputs for the 3-node implicit backward-Euler vertical thermal coupling (Upper Mantle <-> Crust <-> Surface Skin).
struct ImplicitCrustSurfaceSkinInput {
    double previousSurfaceTemperatureKelvin = 0.0;
    double upperMantlePotentialTemperatureKelvin = 0.0;
    double upperMantleMeltFraction = 0.0;
    double upperMantleColumnMassKilogramsPerSquareMeter = 0.0;
    double upperMantleColumnEnthalpyJoulesPerSquareMeter = 0.0;
    double upperMantleRadiogenicFluxWattsPerSquareMeter = 0.0;
    double crustColumnMassKilogramsPerSquareMeter = 0.0;
    double crustColumnEnthalpyJoulesPerSquareMeter = 0.0;
    double crustMeanTemperatureKelvin = 0.0;
    double crustBasaltThicknessMeters = 0.0;
    double crustTotalThicknessMeters = 0.0;
    double crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt = 0.0;
    double crustRadiogenicFluxWattsPerSquareMeter = 0.0;
    double absorbedSolarFluxWattsPerSquareMeter = 0.0;
    double stepDeltaSeconds = 0.0;
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared;
};

} // namespace derivean::simulation::secularThermal
