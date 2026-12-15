#pragma once

namespace derivean::simulation::thermalEvolution {

// Effective volume-weighted thermal, radiative, and phase-percolation properties for one finite-volume cell.
struct CellThermalProperties {
    double thermalConductivityWattsPerMeterKelvin = 0.0;
    double surfaceThermalEmissivity = 0.0;
    double surfaceBondAlbedo = 0.0;
    double meltPercolationThreshold = 0.40;
};

} // namespace derivean::simulation::thermalEvolution
