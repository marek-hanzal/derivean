#pragma once

namespace derivean::engine::surfaceFlowPatch {

// Precomputed piecewise-linear enthalpy branch invariants and radiative skin coefficients for one Backward-Euler cell.
struct TwoLayerThermalCellSystem {
    double specificHeat = 1.0;
    double latentHeat = 0.0;
    double solidusTemperature = 0.0;
    double liquidusTemperature = 0.0;
    double mushBandWidthKelvin = 0.0;
    double latentCapacitySlope = 0.0;
    double bulkMassKilograms = 0.0;
    double skinMassKilograms = 0.0;
    double bulkConstantRightHandSideJoules = 0.0;
    double exchangeConductanceJoulesPerKelvin = 0.0;
    double radiationCoefficientJoulesPerKelvinFourth = 0.0;
    double skinConstantSourceEnergyJoules = 0.0;
    double baseSlope = 0.0;
    double solidusRightHandSide = 0.0;
    double liquidusRightHandSide = 0.0;
    double mushSlope = 0.0;
    bool hasMushBand = false;
};

} // namespace derivean::engine::surfaceFlowPatch
