#pragma once

namespace derivean::simulation::thermalEvolution {

// Effective material thermal, radiative, caloric, and phase-percolation properties for one finite-volume cell.
struct CellThermalProperties {
    double thermalConductivityWattsPerMeterKelvin = 0.0;
    double surfaceThermalEmissivity = 0.0;
    double surfaceBondAlbedo = 0.0;
    double meltPercolationThreshold = 0.40;
    double specificHeatCapacityJoulesPerKilogramKelvin = 0.0;
    double latentHeatOfFusionJoulesPerKilogram = 0.0;
};

} // namespace derivean::simulation::thermalEvolution
