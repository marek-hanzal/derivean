#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::secularThermal {

struct SecularThermalCellState {
    double mantlePotentialTemperatureKelvin = 0.0;
    double lowerMantlePotentialTemperatureKelvin = 0.0;
    double upperMantleColumnMassKilogramsPerSquareMeter = 0.0;
    double upperMantleRadiogenicMassPerSquareMeter = 0.0;
    double lowerMantleRadiogenicMassPerSquareMeter = 0.0;
    double mantleColumnEnthalpyJoulesPerSquareMeter = 0.0;
    double upperMantleColumnEnthalpyJoulesPerSquareMeter = 0.0;
    double lowerMantleColumnEnthalpyJoulesPerSquareMeter = 0.0;
    double surfaceTemperatureKelvin = 0.0;
    double mantleMeltFraction = 0.0;
    double geothermalHeatFluxWattsPerSquareMeter = 0.0;
    // Heat flux leaving the top of the upper mantle (enters crust base when solid crust is present, or surface skin in
    // a bare magma ocean).
    double mantleToCrustHeatFluxWattsPerSquareMeter = 0.0;
    double coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = 0.0;
    double absorbedSolarFluxWattsPerSquareMeter = 0.0;
    double outgoingLongwaveFluxWattsPerSquareMeter = 0.0;
    double thermalLithosphereThicknessMeters = 0.0;
    double mantleDynamicViscosityPascalSeconds = 0.0;
    double mantleConvectionPotentialPascals = 0.0;
    math::Vector3Double mantleHorizontalVelocityMetersPerSecond{};
    double mantleHorizontalSpeedMetersPerSecond = 0.0;
    double mantleUpwellingVelocityMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::secularThermal
