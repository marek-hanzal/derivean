#pragma once

namespace derivean::simulation::interior {

struct InteriorThermalStepResult {
    double updatedSurfaceSpecificEnthalpyEquivalentKelvin = 0.0;
    double updatedMantleTemperatureDeltaKelvin = 0.0;
    double updatedCrustThicknessMeters = 0.0;
    double radiogenicMantleDeltaTemperatureKelvin = 0.0;
    double geothermalSurfaceDeltaEnthalpyEquivalentKelvin = 0.0;
    double geothermalMantleDeltaTemperatureKelvin = 0.0;
    double basalGeothermalFluxWattsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::interior
