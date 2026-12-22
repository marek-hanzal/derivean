#pragma once

namespace derivean::simulation::columnTectonics {

// Substep-constant rate factors and reference physical parameters shared across crustal differentiation passes.
struct CrustalDifferentiationParameters {
    double ridgeRateFactor = 0.0;
    double subductionRateFactor = 0.0;
    double archeanCratonRateFactor = 0.0;
    double decompressionMeltRateFactor = 0.0;
    double meanMantleTemperatureKelvin = 1600.0;
    double ambientReferenceMantleTemperatureKelvin = 1600.0;
    double surfaceGravityMetersPerSecondSquared = 0.0;
    double zeroLiquidSolidFraction = 1.0;
};

} // namespace derivean::simulation::columnTectonics
