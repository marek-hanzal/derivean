#pragma once

#include "column-thermal/constant/ColumnThermalConstants.hpp"

namespace derivean::simulation::columnThermal {

struct ImplicitTwoNodeParameters {
    double areaSquareMeters = 0.0;
    double coreBoundaryAreaSquareMeters = 0.0;
    double coreBoundaryLayerThicknessMeters = referenceCoreMantleBoundaryLayerThicknessMeters;
    double durationSeconds = 0.0;
    double mantleMassKilograms = 0.0;
    double crustMassKilograms = 0.0;
    double felsicMassFraction = 0.0;
    double ironMassFraction = 0.0;
    double crustThicknessMeters = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double crustConductivityWattsPerMeterKelvin = 0.0;
    double emissivity = 0.94;
    // Effective outgoing longwave radiative emissivity after atmospheric greenhouse blanketing (equals emissivity in
    // vacuum when enableAtmosphere == false or tau_IR == 0).
    double effectiveRadiativeEmissivity = 0.0;
    double absorbedSolarFluxWattsPerSquareMeter = 0.0;
    double lateralHeatFluxWattsPerSquareMeter = 0.0;
    double coreTemperatureKelvin = 0.0;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double mantleDepthMeters = 2.89e6;
    double mantleRadiogenicEnergyJoules = 0.0;
    double crustRadiogenicEnergyJoules = 0.0;
};

} // namespace derivean::simulation::columnThermal
