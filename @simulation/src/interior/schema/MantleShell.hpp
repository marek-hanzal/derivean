#pragma once

namespace derivean::simulation::interior {

struct MantleShell {
    double outerRadiusMeters;
    double innerRadiusMeters;
    double sampleRadiusMeters;
    double volumeCubicMeters;
    double outerPressurePascals;
    double innerPressurePascals;
    double samplePressurePascals;
    double gravityMetersPerSecondSquared;
    double referenceDensityKilogramsPerCubicMeter;
    double referenceTemperatureKelvin;
    double temperatureResponseToPotentialTemperature;
    double thermalExpansionPerKelvin;
};

} // namespace derivean::simulation::interior
