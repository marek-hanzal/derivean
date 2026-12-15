#pragma once

namespace derivean::simulation::surfaceFlow {

// Data-driven mixture equation-of-state properties evaluated at an authoritative thermodynamic state's pressure.
// Contains zero material-name flags or hardcoded thresholds.
struct SurfaceFlowMixtureProperties {
    double totalMassKilograms = 0.0;
    double totalVolumeCubicMeters = 0.0;
    double liquidMassKilograms = 0.0;
    double liquidVolumeCubicMeters = 0.0;
    double densityKilogramsPerCubicMeter = 3300.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 1200.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.5e5;
    double firstMeltSolidusTemperatureKelvin = 1400.0;
    double massWeightedSolidusTemperatureKelvin = 1400.0;
    double liquidusTemperatureKelvin = 2000.0;
    double liquidViscosityPascalSeconds = 1.0;
    double solidReferenceViscosityPascalSeconds = 1.0e21;
    double meltPercolationThreshold = 0.40;
    double thermalConductivityWattsPerMeterKelvin = 4.0;
    double surfaceEmissivity = 0.92;
    double surfaceAlbedo = 0.12;
};

} // namespace derivean::simulation::surfaceFlow
