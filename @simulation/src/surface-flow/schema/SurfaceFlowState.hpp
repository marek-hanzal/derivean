#pragma once

#include <vector>

namespace derivean::simulation::surfaceFlow {

// Data-driven continuum state for a single surface-flow control volume.
// Contains zero material-name flags: all flow, drag, radiation, and freezing emerge solely from EOS properties.
struct SurfaceFlowCellState {
    double bedElevationMeters = 0.0;
    double mobileDepthMeters = 0.0;
    double accretedBedThicknessMeters = 0.0;
    // Temperature [K] of accretedBedThicknessMeters (<= 0 falls back to min(substrateTemperatureKelvin, T_lock)).
    double accretedBedTemperatureKelvin = 0.0;
    double temperatureKelvin = 300.0;
    double densityKilogramsPerCubicMeter = 3300.0;
    double liquidMassFraction = 0.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 1200.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.5e5;
    double solidusTemperatureKelvin = 1400.0;
    double liquidusTemperatureKelvin = 2000.0;
    double liquidViscosityPascalSeconds = 1.0;
    double solidReferenceViscosityPascalSeconds = 1.0e21;
    double meltPercolationThreshold = 0.40;
    double thermalConductivityWattsPerMeterKelvin = 4.0;
    double surfaceEmissivity = 0.92;
    double surfaceAlbedo = 0.12;
    double gravityMetersPerSecondSquared = 9.81;
    double tidalPotentialJoulesPerKilogram = 0.0;
    double solarIrradianceWattsPerSquareMeter = 0.0;
    double substrateTemperatureKelvin = 300.0;
    double substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    // Optional open-boundary head relaxation [1/s] for local finite patches (strictly 0 on closed spheres).
    double boundaryPrescribedHeadMeters = 0.0;
    double boundaryRelaxationRatePerSecond = 0.0;
    double boundaryTemperatureKelvin = 0.0;
};

struct SurfaceFlowState {
    std::vector<SurfaceFlowCellState> cells;
    std::vector<double> edgeUnitDischargesSquareMetersPerSecond;
};

} // namespace derivean::simulation::surfaceFlow
