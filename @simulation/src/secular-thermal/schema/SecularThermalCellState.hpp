#pragma once

namespace derivean::simulation::secularThermal {

struct SecularThermalCellState {
    double mantlePotentialTemperatureKelvin = 0.0;
    double mantleColumnEnthalpyJoulesPerSquareMeter = 0.0;
    double surfaceTemperatureKelvin = 0.0;
    double mantleMeltFraction = 0.0;
    double geothermalHeatFluxWattsPerSquareMeter = 0.0;
    double coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = 0.0;
    double absorbedSolarFluxWattsPerSquareMeter = 0.0;
    double outgoingLongwaveFluxWattsPerSquareMeter = 0.0;
    double thermalLithosphereThicknessMeters = 0.0;
};

} // namespace derivean::simulation::secularThermal
