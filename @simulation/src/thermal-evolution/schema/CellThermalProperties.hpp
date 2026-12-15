#pragma once

namespace derivean::simulation::thermalEvolution {

// Effective volume-weighted thermal and radiative properties for one planetary finite-volume cell.
struct CellThermalProperties {
    double thermalConductivityWattsPerMeterKelvin = 0.0;
    double surfaceThermalEmissivity = 0.0;
    double surfaceBondAlbedo = 0.0;
};

} // namespace derivean::simulation::thermalEvolution
