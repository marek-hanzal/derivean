#pragma once

namespace derivean::simulation::planet {

// Post-outgassing column state used for algebraic hydrostatic pressure-contrast CFL bounds (#384).
struct AtmosphereContrastColumn {
    double lowerMassKilogramsPerSquareMeter = 0.0;
    double upperMassKilogramsPerSquareMeter = 0.0;
    double totalMassKilogramsPerSquareMeter = 0.0;
    double lowerTemperatureKelvin = 0.0;
    double upperTemperatureKelvin = 0.0;
    double columnTemperatureKelvin = 0.0;
    double surfaceGeopotentialJoulesPerKilogram = 0.0;
    double interfaceGeopotentialJoulesPerKilogram = 0.0;
};

} // namespace derivean::simulation::planet
