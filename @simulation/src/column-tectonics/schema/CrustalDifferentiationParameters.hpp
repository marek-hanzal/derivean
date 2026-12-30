#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <span>

namespace derivean::simulation::columnTectonics {

// Substep-constant rate factors and reference physical parameters shared across crustal differentiation passes.
struct CrustalDifferentiationParameters {
    double ridgeRateFactor = 0.0;
    double subductionRateFactor = 0.0;
    double archeanCratonRateFactor = 0.0;
    double decompressionMeltRateFactor = 0.0;
    double meanMantleTemperatureKelvin = 1600.0;
    double mantleTemperatureStandardDeviationKelvin = 0.0;
    double ambientReferenceMantleTemperatureKelvin = 1600.0;
    double planetaryHydrationFraction = 1.0;
    double surfaceGravityMetersPerSecondSquared = 0.0;
    double zeroLiquidSolidFraction = 1.0;
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds;
    std::span<const double> cellEdgeSubductedBasaltMassKilograms;
    std::span<const double> cellExtensionalDivergenceGate;
    std::span<const double> cellLateralDivergenceFraction;
};

} // namespace derivean::simulation::columnTectonics
