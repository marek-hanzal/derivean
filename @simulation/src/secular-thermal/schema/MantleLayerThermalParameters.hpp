#pragma once

namespace derivean::simulation::secularThermal {

// Precomputed per-layer enthalpy-temperature inversion parameters for a fixed column mass.
struct MantleLayerThermalParameters {
    double columnMassKilogramsPerSquareMeter = 0.0;
    double sensibleHeatCapacityJoulesPerSquareMeterKelvin = 0.0;
    double inverseSensibleHeatCapacitySquareMeterKelvinPerJoule = 0.0;
    double totalLatentHeatJoulesPerSquareMeter = 0.0;
    double solidusEnthalpyJoulesPerSquareMeter = 0.0;
    double liquidusEnthalpyJoulesPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::secularThermal
